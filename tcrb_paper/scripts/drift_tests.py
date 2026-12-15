"""Tests of the post-freeze systematic model (6 Dec 2026): XP colour term fixed + per-FoV along-scan drift.

Model (as joint_fit.py --chrom-xp ... --xp-zero 0.030 --ba-drift 5): the chromatic shift is fixed at Gaia's colour
factor x (nu_used - nu_XP,k), with no free parameter; each field of view has its own constant along-scan offset, and
their difference drifts as a 5th-order polynomial in time (basic-angle type): P, F, (P - F) tau^k, k = 1..5
(4th order until 15 Dec 2026).
This is a fast linear version (fixed P, circular orbit,
Thiele-Innes constants linear, one fitted noise floor), as chrom_tests.py was for the frozen colour-factor model.

  validate  T CrB: linear fit vs the MCMC; sequence none / XP / XP + drift; phase-locked chromatic harmonics
  controls  the 5 control stars: drift significance, noise floors, spurious orbits, within-transit colour slopes
  inject    control abscissae + T CrB's orbit (3 inclinations) + k x T CrB's fitted drift + noise up to T CrB's
            floor; recovered with and without the drift terms

    PYTHONPATH=. python tcrb_paper/scripts/drift_tests.py [validate controls inject] [--nreal 100]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import chrom_tests as CT  # noqa: E402
from dr4triples.dayzero.epochfit import fit_jitter, thiele_innes_to_campbell, wls  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
BASE = "xpfix_badrift5_fdxp_q"
DRIFT = "ba5"            # adopted drift model (BA4 until 15 Dec 2026); an int N means a per-FoV polynomial of order N
NU_USED, XP_ZERO = 1.3305, 0.030


def fov_of(tr):
    return ((tr.transit_id.values.astype(np.int64) >> 15) & 1).astype(bool)


def add_ccd_info(tr, ea):
    """1/sigma^2-weighted colour factor per transit and the within-transit chromatic slope (Delta nu)."""
    e = ea.set_index("transit_id")
    cfw, dnu, dnu_err = [], [], []
    for tid in tr.transit_id.values:
        r = e.loc[int(tid)]
        u = np.asarray(r.used_by_agis_al, bool)
        x = np.asarray(r.centroid_pos_al, float)[u]
        s = np.asarray(r.centroid_pos_error_al, float)[u]
        c = np.asarray(r.colour_factor_al, float)[u]
        w = 1 / s ** 2
        cfw.append(np.sum(w * c) / w.sum())
        if u.sum() >= 4:
            X = np.column_stack([np.ones_like(c), c])
            cov = np.linalg.inv(X.T @ (X * w[:, None]))
            b = cov @ (X.T @ (w * x))
            dnu.append(b[1]); dnu_err.append(np.sqrt(cov[1, 1]))
        else:
            dnu.append(np.nan); dnu_err.append(np.nan)
    tr = tr.copy()
    tr["cfw"], tr["dnu"], tr["dnu_err"] = cfw, dnu, dnu_err
    tr["fov"] = fov_of(tr)
    return tr


def drift_cols(tr, drift):
    """Columns of the drift model: int N -> (P, F) x tau^0..N; "baN" -> P, F, (P - F) tau^1..N; -1/None -> none."""
    tau = (tr.jd.values - CT.T_ASTROM) / 365.25
    P_, F_ = (~tr.fov.values).astype(float), tr.fov.values.astype(float)
    if isinstance(drift, str):
        return [P_, F_] + [(P_ - F_) * tau ** k for k in range(1, int(drift[2:]) + 1)]
    if drift is None or drift < 0:
        return []
    return [v * tau ** k for k in range(drift + 1) for v in (P_, F_)]


def design(tr, drift, phase: int = 0, cf_quad: bool = False):
    X = CT.design(tr, -1)                                    # 5 astrometric + 4 Thiele-Innes columns
    tau = (tr.jd.values - CT.T_ASTROM) / 365.25
    cols = drift_cols(tr, drift)
    if cf_quad:
        cols += [tr.cfw.values * tau ** k for k in range(3)]
    M = 2 * np.pi * (tr.jd.values - CT.T_REF) / CT.P
    for h in range(1, phase + 1):
        cols += [tr.cfw.values * np.cos(h * M), tr.cfw.values * np.sin(h * M)]
    return np.column_stack([X] + cols) if cols else X


def fit(tr, w, drift, floor=None, nmc=0, seed=0, phase=0, cf_quad=False):
    X = design(tr, drift, phase, cf_quad)
    sig0 = tr.sig.values
    mask = np.ones(len(w), bool)
    s = fit_jitter(X, w, sig0, mask) if floor is None else floor
    c, C, chi2, dof = wls(X, w, np.sqrt(sig0 ** 2 + s ** 2), mask)
    B, A, G, F = c[5:9]
    al, inc, Om, om = thiele_innes_to_campbell(A, B, F, G)
    out = {"alpha": float(al), "i": float(inc), "Omega": float(Om), "omega": float(om), "floor": float(s),
           "chi2": float(chi2), "dof": int(dof), "extra": [float(x) for x in c[9:]],
           "extra_err": [float(np.sqrt(C[j, j])) for j in range(9, len(c))]}
    if nmc:
        d = np.random.default_rng(seed).multivariate_normal(c[5:9], C[5:9, 5:9], nmc)
        a_, i_, *_ = thiele_innes_to_campbell(d[:, 1], d[:, 0], d[:, 3], d[:, 2])
        out["alpha_pc"] = np.percentile(a_, [16, 50, 84]).tolist()
        out["i_pc"] = np.percentile(i_, [16, 50, 84]).tolist()
    return out


def drift_signal(tr, coef, drift=DRIFT):
    """coef ordered as the drift_cols(drift) columns (= joint_fit's --ba-drift / --al-drift columns)."""
    return sum(c * v for c, v in zip(coef, drift_cols(tr, drift)))


def load_tcrb():
    ea = pd.read_parquet(HERE / "data/EpochAstrometryGoldenSample.parquet")
    tr = add_ccd_info(CT.load_tcrb(), ea)
    xp = pd.read_csv(HERE / "results/nu_eff_xp_bb_E0.10.csv").sort_values("jd")
    nu = tr[["transit_id"]].merge(xp[["transit_id", "nu_xp"]], on="transit_id", how="left").nu_xp.to_numpy(copy=True)
    m = ~np.isfinite(nu)
    nu[m] = np.interp(tr.jd.values[m], xp.jd.values, xp.nu_xp.values)
    tr["xp_shift"] = tr.cfw.values * (NU_USED - (nu - XP_ZERO))
    return tr


def load_controls():
    c = pd.read_csv(HERE / "data/controls/controls.csv")
    ea = pd.read_parquet(HERE / "data/controls/epoch_astrometry_controls.parquet")
    out = {}
    for sid, ra, dec, g, bprp in zip(c.source_id.astype("int64"), c.ra, c.dec, c.phot_g_mean_mag, c.bp_rp):
        e = ea[ea.source_id == sid]
        out[int(sid)] = (add_ccd_info(CT.transits(e, ra, dec), e), float(g), float(bprp))
    return out


def wmean(x, e):
    ok = np.isfinite(x) & np.isfinite(e)
    w = 1 / e[ok] ** 2
    return float(np.sum(w * x[ok]) / w.sum()), float(1 / np.sqrt(w.sum()))


def validate():
    tr = load_tcrb()
    wx = tr.w.values - tr.xp_shift.values
    rows = {}
    for lab, w, dr, ph, cq in (("none", tr.w.values, -1, 0, False), ("xp", wx, -1, 0, False),
                               ("drift", tr.w.values, DRIFT, 0, False), ("xp+drift", wx, DRIFT, 0, False),
                               ("xp+drift+phase1", wx, DRIFT, 1, False), ("xp+drift+phase2", wx, DRIFT, 2, False),
                               ("xp+phase2", wx, -1, 2, False), ("xp+drift+cfquad", wx, DRIFT, 0, True)):
        r = fit(tr, w, dr, nmc=4000, phase=ph, cf_quad=cq)
        rows[lab] = r
        print(f"  {lab:18s} chi2 {r['chi2']:.1f}/{r['dof']}  floor {r['floor']:.3f}  alpha {r['alpha_pc'][1]:.3f}  "
              f"i {r['i_pc'][1]:.1f} [{r['i_pc'][0]:.1f},{r['i_pc'][2]:.1f}]  Omega {r['Omega']:.1f}")
    # nested comparisons at the floor of the larger model
    f2 = rows["xp+drift"]["floor"]
    cmp = {}
    cfg = {"xp": (wx, -1, 0, False), "xp+drift": (wx, DRIFT, 0, False), "xp+drift+phase1": (wx, DRIFT, 1, False),
           "xp+drift+phase2": (wx, DRIFT, 2, False), "xp+drift+cfquad": (wx, DRIFT, 0, True),
           "drift": (tr.w.values, DRIFT, 0, False), "none": (tr.w.values, -1, 0, False)}
    for big, small in (("xp+drift", "xp"), ("xp+drift+phase1", "xp+drift"), ("xp+drift+phase2", "xp+drift"),
                       ("xp+drift+cfquad", "xp+drift"), ("xp+drift", "drift"), ("drift", "none")):
        fl = rows[big]["floor"]
        a = fit(tr, cfg[small][0], cfg[small][1], floor=fl, phase=cfg[small][2], cf_quad=cfg[small][3])
        b = fit(tr, cfg[big][0], cfg[big][1], floor=fl, phase=cfg[big][2], cf_quad=cfg[big][3])
        from scipy.stats import chi2 as C2
        k = a["dof"] - b["dof"]
        cmp[f"{big} vs {small}"] = {"dchi2": a["chi2"] - b["chi2"], "k": int(k), "p": float(C2.sf(a["chi2"] - b["chi2"], k)),
                                    "floor": fl, "di": rows[big]["i_pc"][1] - rows[small]["i_pc"][1]}
        print(f"  {big} vs {small}: dchi2 {a['chi2'] - b['chi2']:.1f} for {k} (p {cmp[f'{big} vs {small}']['p']:.3g}) at floor {fl:.3f}")
    # phase-locked terms instead of the drift, at the drift model's floor
    a = fit(tr, wx, -1, floor=f2); b = fit(tr, wx, -1, floor=f2, phase=2); c = fit(tr, wx, DRIFT, floor=f2)
    cmp["phase2 alone vs drift alone (at drift floor)"] = {"dchi2_phase2": a["chi2"] - b["chi2"], "dchi2_drift": a["chi2"] - c["chi2"],
                                                            "floor_phase2_fitted": rows["xp+phase2"]["floor"], "floor_drift_fitted": f2}
    print("  ", cmp["phase2 alone vs drift alone (at drift floor)"])
    dn, de = wmean(tr.dnu.values, tr.dnu_err.values)
    ds = drift_signal(tr, rows["xp+drift"]["extra"])
    dP, dF = ds[~tr.fov.values], ds[tr.fov.values]
    rms_uas = float(1e3 * np.sqrt(np.mean(np.r_[dP - dP.mean(), dF - dF.mean()] ** 2)))
    return {"fits": rows, "comparisons": cmp, "within_transit_dnu": [dn, de], "drift_rms_uas": rms_uas}


def controls(ctrl):
    res = []
    for sid, (tr, g, bprp) in ctrl.items():
        r0 = fit(tr, tr.w.values, -1, nmc=2000)
        r2 = fit(tr, tr.w.values, DRIFT, nmc=2000)
        dsig = drift_signal(tr, r2["extra"])
        dP, dF = dsig[~tr.fov.values], dsig[tr.fov.values]
        a = fit(tr, tr.w.values, -1, floor=r2["floor"])
        dn, de = wmean(tr.dnu.values, tr.dnu_err.values)
        res.append({"source_id": sid, "G": g, "bp_rp": bprp, "n": len(tr), "n_ffov": int(tr.fov.sum()),
                    "floor_none": r0["floor"], "floor_drift": r2["floor"], "dchi2_drift": a["chi2"] - r2["chi2"],
                    "alpha_none": r0["alpha"], "alpha_drift": r2["alpha"], "drift_coef_uas": [x * 1e3 for x in r2["extra"]],
                    "drift_err_uas": [x * 1e3 for x in r2["extra_err"]], "dnu_within": dn, "dnu_within_err": de,
                    "fov_diff_rms_uas": float(1e3 * np.sqrt(np.mean(np.r_[dP - dP.mean(), dF - dF.mean()] ** 2)))})
    df = pd.DataFrame(res)
    with pd.option_context("display.width", 250, "display.max_colwidth", 80):
        print(df.round(4).to_string())
    return df


def inject(ctrl, nreal: int, seed: int = 1):
    js = json.loads((HERE / f"results/joint_{BASE}.json").read_text())
    po = js["posterior"]
    orb = dict(alpha=po["alpha_mas"][0], omega=po["omega_deg"][0], Omega=po["Omega_deg"][0])
    coef = [c[0] for c in js["chrom_coef_bestfit"]]            # drift columns of the baseline (mas)
    floor = float(np.sqrt(np.mean([po["s_ast_mas"][0] ** 2, po["s_ast1_mas"][0] ** 2])))
    rng = np.random.default_rng(seed)
    rows = []
    for sid, (tr, g, bprp) in ctrl.items():
        base = fit(tr, tr.w.values, -1)
        extra = np.sqrt(max(floor ** 2 - base["floor"] ** 2, 0))
        for i_true in (60.0, 65.0, 70.0):
            for k in (0.0, 1.0, 2.0):
                for mode in ("TCrB", "random"):
                    for n in range(nreal):
                        Om = orb["Omega"] if mode == "TCrB" else rng.uniform(0, 360)
                        w = (tr.w.values + CT.orbit_signal(tr, orb["alpha"], i_true, Om, orb["omega"])
                             + k * drift_signal(tr, coef) + rng.normal(0, extra, len(tr)))
                        for dr in (-1, DRIFT):
                            r = fit(tr, w, dr)
                            rows.append({"source_id": sid, "i_true": i_true, "k": k, "mode": mode, "drift": str(dr),
                                         "alpha": r["alpha"], "i": r["i"], "floor": r["floor"]})
    df = pd.DataFrame(rows)
    df["di"] = df.i - df.i_true
    df["dalpha"] = df.alpha - orb["alpha"]
    df.to_csv(HERE / "results/drift_injection.csv", index=False)
    g = df.groupby(["mode", "k", "i_true", "drift"])
    summ = g.agg(n=("di", "size"), di_med=("di", "median"),
                 di_hw=("di", lambda x: 0.5 * (np.percentile(x, 84) - np.percentile(x, 16))),
                 dalpha_med=("dalpha", "median"), floor=("floor", "median")).round(3)
    with pd.option_context("display.width", 200, "display.max_rows", 200):
        print(summ.to_string())
    return {"orbit": orb, "drift_coef": coef, "floor": floor, "summary": summ.reset_index().to_dict("records")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", nargs="*", default=["validate", "controls", "inject"])
    ap.add_argument("--nreal", type=int, default=100)
    a = ap.parse_args()
    f = HERE / "results/drift_tests.json"
    out = json.loads(f.read_text()) if f.exists() else {}
    if "validate" in a.what:
        out["validate"] = validate()
    ctrl = load_controls() if ("controls" in a.what or "inject" in a.what) else None
    if "controls" in a.what:
        out["controls"] = controls(ctrl).to_dict("records")
    if "inject" in a.what:
        out["inject"] = inject(ctrl, a.nreal)
    f.write_text(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
