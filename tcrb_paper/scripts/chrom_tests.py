"""Tests of the chromatic (delta nu_eff x colour_factor_al) orbit model used for T CrB.

Fast linear version of joint_fit.py's astrometric part: at fixed P (circular orbit, same T_REF), the abscissae
are linear in 5 astrometric parameters + 4 Thiele-Innes constants + chromatic terms cf * tau^k (k <= 2). A
per-transit noise floor is fitted so that the model has chi2/nu = 1 (as in dayzero.epochfit).

  validate  T CrB itself: does the linear fit reproduce the joint-fit i (62 deg without, 69 deg with chrom terms)?
            Also adds phase-locked chromatic terms cf*cos(hM), cf*sin(hM), h = 1..2.
  controls  the 5 null-test control stars: chromatic coefficients, spurious orbit, with and without chrom terms
  inject    control-star abscissae + T CrB's orbit (various i) + T CrB-like delta nu(t) x the control's own
            colour factors + extra noise up to T CrB's floor; recover with and without chrom terms

    PYTHONPATH=. python tcrb_paper/scripts/chrom_tests.py [validate|controls|inject] [--nreal 100]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table

from dr4triples.config import load_config
from dr4triples.dayzero import epochs, load_dz
from dr4triples.dayzero.epochfit import campbell_to_thiele_innes, fit_jitter, thiele_innes_to_campbell, wls

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parents[1]
P = 227.5494
T_REF = 2457389.0
T_ASTROM = 2457936.875
TCRB = dict(alpha=0.485, i=69.2, Omega=356.2, omega=223.2)       # fixP_chrom2 posterior medians
TCRB_CHROM = np.array([0.0041, 0.0196, 0.0138])                  # delta nu_eff(tau) polynomial, um^-1
TCRB_FLOOR = 0.088                                               # mas, after the chromatic correction


def transits(ea: pd.DataFrame, ra: float, dec: float) -> pd.DataFrame:
    """Per-transit abscissae exactly as the day-zero pipeline makes them, plus mean colour_factor_al."""
    dz = load_dz(load_config(ROOT / "config.yaml"))
    tr = epochs.normalise_astrometry(Table.from_pandas(ea.drop(columns=[c for c in ea.columns
                                     if c not in ("source_id", "transit_id", "obs_time_tcb", "scan_pos_angle",
                                                  "parallax_factor_al", "centroid_pos_al", "centroid_pos_error_al",
                                                  "used_by_agis_al")])), dz, ra, dec)
    e = ea.set_index("transit_id")
    cf = []
    for tid in tr.transit_id.values:
        r = e.loc[int(tid)]
        u = np.asarray(r.used_by_agis_al, bool)
        cf.append(np.nanmean(np.asarray(r.colour_factor_al, float)[u]) if u.any() else np.nan)
    tr["cf"] = cf
    return tr[np.isfinite(tr.cf)].reset_index(drop=True)


def design(tr: pd.DataFrame, chrom: int, phase: int = 0):
    t = tr.jd.values
    sp, cp = np.sin(tr.psi.values), np.cos(tr.psi.values)
    tau = (t - T_ASTROM) / 365.25
    M = 2 * np.pi * (t - T_REF) / P
    X, Y = np.cos(M), np.sin(M)
    cols = [sp, cp, tau * sp, tau * cp, tr.pf.values, X * sp, X * cp, Y * sp, Y * cp]  # TI coefs: B, A, G, F
    cols += [tr.cf.values * tau ** k for k in range(chrom + 1)]
    # phase-locked chromatic error: delta nu_eff varying with orbital phase (harmonics 1..phase)
    for h in range(1, phase + 1):
        cols += [tr.cf.values * np.cos(h * M), tr.cf.values * np.sin(h * M)]
    return np.column_stack(cols)


def orbit_signal(tr, alpha, i, Omega, omega):
    A, B, F, G = campbell_to_thiele_innes(alpha, i, Omega, omega)
    M = 2 * np.pi * (tr.jd.values - T_REF) / P
    X, Y = np.cos(M), np.sin(M)
    return (B * X + G * Y) * np.sin(tr.psi.values) + (A * X + F * Y) * np.cos(tr.psi.values)


def chrom_signal(tr, coef):
    tau = (tr.jd.values - T_ASTROM) / 365.25
    return tr.cf.values * sum(c * tau ** k for k, c in enumerate(coef))


def fit(tr, w, chrom: int, floor: float | None = None, nmc: int = 0, seed: int = 0, phase: int = 0):
    """Linear fit; floor=None fits the noise floor. Returns elements (+ MC percentiles if nmc)."""
    X = design(tr, chrom, phase)
    sig0 = tr.sig.values
    mask = np.ones(len(w), bool)
    s = fit_jitter(X, w, sig0, mask) if floor is None else floor
    sig = np.sqrt(sig0 ** 2 + s ** 2)
    c, C, chi2, dof = wls(X, w, sig, mask)
    B, A, G, F = c[5:9]
    al, inc, Om, om = thiele_innes_to_campbell(A, B, F, G)
    out = {"alpha": float(al), "i": float(inc), "Omega": float(Om), "omega": float(om), "floor": float(s),
           "chi2": float(chi2), "dof": int(dof), "chrom": [float(x) for x in c[9:]],
           "chrom_err": [float(np.sqrt(C[j, j])) for j in range(9, len(c))]}
    if nmc:
        d = np.random.default_rng(seed).multivariate_normal(c[5:9], C[5:9, 5:9], nmc)
        a_, i_, *_ = thiele_innes_to_campbell(d[:, 1], d[:, 0], d[:, 3], d[:, 2])
        out["alpha_pc"] = np.percentile(a_, [16, 50, 84]).tolist()
        out["i_pc"] = np.percentile(i_, [16, 50, 84]).tolist()
    # correlation of the TI block with the chromatic block (how much they can trade)
    if X.shape[1] > 9:
        R = C / np.sqrt(np.outer(np.diag(C), np.diag(C)))
        out["max_corr_TI_chrom"] = float(np.max(np.abs(R[5:9, 9:])))
    return out


def load_tcrb(keep_all: bool = False):
    ea = pd.read_parquet(HERE / "data/EpochAstrometryGoldenSample.parquet")
    tr = transits(ea, 239.8757, 25.9202)
    if not keep_all:                                   # same data-quality exclusions as joint_fit.load()
        from joint_fit import EXCLUDE_TRANSITS
        tr = tr[~tr.transit_id.isin(set(EXCLUDE_TRANSITS))].reset_index(drop=True)
    return tr


def load_controls():
    c = pd.read_csv(HERE / "data/controls/controls.csv")
    ea = pd.read_parquet(HERE / "data/controls/epoch_astrometry_controls.parquet")
    out = {}
    for sid, ra, dec, g, bprp in zip(c.source_id.astype("int64"), c.ra, c.dec, c.phot_g_mean_mag, c.bp_rp):
        out[int(sid)] = (transits(ea[ea.source_id == sid], ra, dec), g, bprp)
    return out


def validate():
    tr = load_tcrb()
    print(f"T CrB: {len(tr)} transits; colour_factor_al mean {tr.cf.mean():.2f}, sd {tr.cf.std():.2f}")
    rows = {}
    for ch, ph in ((-1, 0), (0, 0), (1, 0), (2, 0), (-1, 1), (-1, 2), (2, 1), (2, 2)):
        r = fit(tr, tr.w.values, ch, nmc=4000, phase=ph)
        rows[f"{ch},{ph}"] = r
        print(f"  chrom order {ch:2d} phase harm {ph}: chi2 {r['chi2']:.1f}/{r['dof']}  alpha {r['alpha_pc'][1]:.3f} [{r['alpha_pc'][0]:.3f},{r['alpha_pc'][2]:.3f}]  "
              f"i {r['i_pc'][1]:.1f} [{r['i_pc'][0]:.1f},{r['i_pc'][2]:.1f}]  Omega {r['Omega']:.1f}  "
              f"floor {r['floor']:.3f}  chrom {np.round(r['chrom'], 4).tolist()}  "
              f"max|corr(TI,chrom)| {r.get('max_corr_TI_chrom', 0):.2f}")
    return rows


def controls(ctrl):
    res = []
    for sid, (tr, g, bprp) in ctrl.items():
        for ch in (-1, 2):
            r = fit(tr, tr.w.values, ch, nmc=2000)
            dchi = None
            res.append({"source_id": sid, "G": g, "bp_rp": bprp, "n": len(tr), "cf_sd": tr.cf.std(), "chrom_order": ch,
                        "alpha": r["alpha"], "i": r["i"], "floor": r["floor"], "chrom": r["chrom"],
                        "chrom_err": r["chrom_err"]})
        # significance of the chromatic block at the control's own floor
        r0 = fit(tr, tr.w.values, -1)
        r2 = fit(tr, tr.w.values, 2, floor=r0["floor"])
        res[-1]["dchi2_chrom"] = r0["chi2"] - r2["chi2"]
    df = pd.DataFrame(res)
    with pd.option_context("display.width", 220, "display.max_colwidth", 60):
        print(df.round(4).to_string())
    return df


def inject(ctrl, nreal: int, seed: int = 1):
    rng = np.random.default_rng(seed)
    cases = []
    for i_true in (55.0, 62.0, 69.0):
        for k in (0.0, 1.0, 2.0):
            for Om in (TCRB["Omega"], None):         # T CrB's geometry, or Omega random per realisation
                cases.append((i_true, k, Om))
    rows = []
    for sid, (tr, g, bprp) in ctrl.items():
        base = fit(tr, tr.w.values, -1)                       # the control's own noise floor
        extra = np.sqrt(max(TCRB_FLOOR ** 2 - base["floor"] ** 2, 0))
        for (i_true, k, Om) in cases:
            for n in range(nreal):
                Om_n = Om if Om is not None else rng.uniform(0, 360)
                w = (tr.w.values + orbit_signal(tr, TCRB["alpha"], i_true, Om_n, TCRB["omega"])
                     + k * chrom_signal(tr, TCRB_CHROM) + rng.normal(0, extra, len(tr)))
                for ch in (-1, 2):
                    r = fit(tr, w, ch)
                    rows.append({"source_id": sid, "i_true": i_true, "chrom_scale": k,
                                 "Omega_mode": "TCrB" if Om is not None else "random", "chrom_order": ch,
                                 "alpha": r["alpha"], "i": r["i"], "floor": r["floor"]})
    df = pd.DataFrame(rows)
    df["di"] = df.i - df.i_true
    df["dalpha"] = df.alpha - TCRB["alpha"]
    df.to_csv(HERE / "results/chrom_injection.csv", index=False)
    g = df.groupby(["Omega_mode", "chrom_scale", "i_true", "chrom_order"])
    summ = g.agg(n=("di", "size"), di_med=("di", "median"), di_sd=("di", "std"),
                 dalpha_med=("dalpha", "median"), dalpha_sd=("dalpha", "std"), floor=("floor", "median")).round(3)
    with pd.option_context("display.width", 200, "display.max_rows", 200):
        print(summ.to_string())
    per_star = df[(df.Omega_mode == "TCrB")].groupby(["source_id", "chrom_scale", "i_true", "chrom_order"]).di.median()
    print("\nper-star median di (T CrB geometry):")
    print(per_star.unstack(["chrom_order"]).round(2).to_string())
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", nargs="*", default=["validate", "controls", "inject"])
    ap.add_argument("--nreal", type=int, default=100)
    a = ap.parse_args()
    out = {}
    if "validate" in a.what:
        out["validate"] = validate()
    ctrl = load_controls() if ("controls" in a.what or "inject" in a.what) else None
    if ctrl:
        for sid, (tr, g, bprp) in ctrl.items():
            print(f"control {sid}: G {g:.2f} BP-RP {bprp:.2f}, {len(tr)} transits, cf mean {tr.cf.mean():.2f} sd {tr.cf.std():.2f}")
    if "controls" in a.what:
        out["controls"] = controls(ctrl).to_dict("records")
    if "inject" in a.what:
        inject(ctrl, a.nreal)
    (HERE / "results/chrom_tests.json").write_text(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
