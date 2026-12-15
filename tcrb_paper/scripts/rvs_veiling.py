"""Veiling of the giant's absorption lines in the DR4 epoch RVS spectra: an independent test of the XP decomposition.

If featureless hot light contributes a fraction f_k of the continuum in the RVS window at epoch k, the giant's
pseudo-continuum-normalised line depths scale as (1 - f_k). Per epoch:
  1. shift the spectrum to the giant's rest frame (its own epoch RV; the orbit for the epochs without one);
  2. fit F_k(lam) = p0 + p1 (lam - 858) + p2 D(lam) over line pixels outside the masked windows, where
     D = 1 - median rest-frame spectrum; the depth scale is s_k = -p2 / p0 (the linear term absorbs residual
     pseudo-continuum tilts).
Then, for each XP decomposition, fit s_k = A (1 - beta f_k), with A free (it absorbs the template's own dilution)
and an intrinsic scatter added to the per-epoch errors so that chi2/dof = 1. beta = observed/predicted veiling:
beta = 1 means the decomposition predicts the variable red hot light correctly. Uncertainties are bootstrapped over
epochs. Noise in the predicted f_k biases beta low; the bias is estimated from pairs of transits a few hours apart
(beta_dilution_corrected, an upper limit because those pairs also contain any real flickering).

f_k is the decomposition's featureless hot continuum (disc + nebular) averaged over the true SED in 846-870 nm.
Emission-line groups contribute nothing inside the RVS window (O I 844.9 nm lies outside it). For the older
decompositions, only the instrument-space f_860 (RP pixels at 850-870 nm, line flux included) is available; it
is used for those, and for the baseline as a cross-check.

The Ca II triplet is masked by default: its cores and wings are filled in by Ca II emission that varies with the
hot component. It is also fitted on its own (--only-ca) to show this.

    PYTHONPATH=. python tcrb_paper/scripts/rvs_veiling.py
"""
import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).parent))
import xpfwd as F  # noqa: E402
from xp_fwdfit import KLAM, kappa  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
C_KMS = 2.99792458e5
P, T_MAXV = 227.5494, 2455427.51
LAM = np.linspace(846.0, 870.0, 961)                       # RVS epoch-spectrum sampling [nm, vacuum]
CA = (850.035, 854.444, 866.452)                           # Ca II triplet
PASCHEN_NI = (846.96, 860.08, 863.16, 868.27)              # P17, P14, N I (possible weak emission); vacuum wavelengths
DECOMPS = {   # tag: label
    "bb_E0.10": "Baseline: giant family (free colour) + blackbody + nebular + lines",
    "bb_E0.08": "Baseline at E(B-V) = 0.08",
    "bb_E0.12": "Baseline at E(B-V) = 0.12",
    "phys": "Physical steady-state disc (Mdot per epoch; systematics check)",
    "fam_free_E0.08": "Phenomenological disc shape, T* = 6e5 K (superseded)",
    "disc_fixed_E0.08": "Disc, fixed template mixture (superseded)",
    "baseline": "Empirical A-star hot templates (superseded)",
}


def mask(only_ca=False, ca_half=1.0, mask_pni=True):
    m = (LAM > 846.6) & (LAM < 869.6)
    near_ca = np.zeros_like(m)
    for lc in CA:
        near_ca |= np.abs(LAM - lc) < ca_half
    if only_ca:
        return m & near_ca
    m &= ~near_ca
    if mask_pni:
        for lc in PASCHEN_NI:
            m &= np.abs(LAM - lc) > 0.3
    return m


def load_rest():
    s = pd.read_parquet(HERE / "data/RvsEpochSpectrumGoldenSample.parquet")
    r = pd.read_parquet(HERE / "data/RvsEpochParametersSingle.parquet")
    m = s.merge(r[["transit_id", "radial_velocity", "rv_validity_flag", "grvs_mag"]], on="transit_id", how="left")
    m = m[~m.is_contaminated].reset_index(drop=True)
    js = json.loads((HERE / "results/joint_xpfix_badrift5_fdxp_q.json").read_text())
    K, gam = js["best_fit"]["K"], js["best_fit"]["gamma0"]
    jd = 2455197.5 + m.obs_time_rv.values
    rv = np.where(m.rv_validity_flag.fillna(False), m.radial_velocity.astype(float),
                  gam + K * np.cos(2 * np.pi * (jd - T_MAXV) / P))
    Fl = np.stack(m.flux.values).astype(float)
    Er = np.stack(m.flux_error.values).astype(float)
    shift = lambda y, v: np.interp(LAM, LAM / (1 + v / C_KMS), y, left=np.nan, right=np.nan)  # noqa: E731
    rest = np.array([shift(f, v) for f, v in zip(Fl, rv)])
    err = np.array([shift(e, v) for e, v in zip(Er, rv)])
    return m.assign(jd=jd, rv_used=rv, rv_from_orbit=~m.rv_validity_flag.fillna(False)), rest, err


def depth_scales(rest, err, D, sel):
    x = LAM - 858.0
    out = []
    for f, e in zip(rest, err):
        g = sel & np.isfinite(f) & np.isfinite(e) & (e > 0)
        A = np.column_stack([np.ones(g.sum()), x[g], D[g]]) / e[g, None]
        p, *_ = np.linalg.lstsq(A, f[g] / e[g], rcond=None)
        res = f[g] / e[g] - A @ p
        cov = np.linalg.inv(A.T @ A) * max(1.0, res @ res / (g.sum() - 3))
        s = -p[2] / p[0]
        jac = np.array([p[2] / p[0] ** 2, 0.0, -1 / p[0]])
        out.append((s, float(np.sqrt(jac @ cov @ jac))))
    return np.array(out)


def fit_beta(s, es, f):
    """Weighted fit s = A (1 - beta f) = a + b f; intrinsic scatter set so that chi2/dof = 1."""
    def wls(tau):
        w = 1 / (es ** 2 + tau ** 2)
        X = np.column_stack([np.ones_like(f), f])
        cov = np.linalg.inv(X.T @ (X * w[:, None]))
        ab = cov @ (X.T @ (w * s))
        chi2 = np.sum(w * (s - X @ ab) ** 2)
        return ab, chi2
    tau = 0.0
    if wls(0.0)[1] > len(s) - 2:
        lo, hi = 0.0, 1.0
        for _ in range(60):
            tau = 0.5 * (lo + hi)
            lo, hi = (tau, hi) if wls(tau)[1] > len(s) - 2 else (lo, tau)
    (a, b), _ = wls(tau)
    return float(-b / a), float(a), float(tau)


def sed_frac_rvs(tag):
    """Featureless hot fraction of the true SED in 846-870 nm, per epoch, for the free-disc decompositions."""
    js = json.loads((HERE / f"results/xp_hotfrac_{tag}.json").read_text())
    if js.get("disc_mode") not in ("free", "bb"):
        return None
    fam = np.load(HERE / "data/templates/giant_family.npz")
    c = js["giant_mix"]["family_c"]
    red = 10 ** (-0.4 * js["E_BV_best"] * KLAM)
    kap = kappa()
    w = (F.LAM >= 846) & (F.LAM <= 870)

    def unit_mean(sed):
        s = sed * red
        return float(s[w].mean() / (kap * F.g_flux(s)))
    giant = np.exp(np.array([np.polyval(fam["coef"][:, k], c) for k in range(len(F.LAM))]))
    ug, ud, un = unit_mean(giant), unit_mean(F.disc(js["T_hot_best"], js["t_star"])), unit_mean(F.nebular_h())
    x = pd.read_csv(HERE / f"results/xp_hotfrac_{tag}.csv")
    if "f_rvs_sed" in x:                                       # written by xp_physfit.py itself
        return pd.Series(x.f_rvs_sed.values, index=x.transit_id.values)
    hot = x.G_continuum * ud + x.G_nebular * un
    return pd.Series((hot / (hot + x.f_giant * ug)).values, index=x.transit_id.values)


def phys_frac_rvs(tag):
    """Featureless hot fraction in 846-870 nm for the physical-disc fits (xp_physfit.py, Mdot per epoch)."""
    from xp_physfit import disc_flux
    js = json.loads((HERE / f"results/xp_physfit_{tag}.json").read_text())
    x = pd.read_csv(HERE / f"results/xp_physfit_{tag}.csv")
    fam = np.load(HERE / "data/templates/giant_family.npz")
    red = 10 ** (-0.4 * js["E_BV"] * KLAM)
    kap = kappa()
    w = (F.LAM >= 846) & (F.LAM <= 870)

    def unit_mean(sed):
        s = sed * red
        return float(s[w].mean() / (kap * F.g_flux(s)))
    ug = unit_mean(np.exp(np.array([np.polyval(fam["coef"][:, k], js["c_map"]) for k in range(len(F.LAM))])))
    un = unit_mean(F.nebular_h())
    ud = np.array([unit_mean(disc_flux(10 ** lm, js["m_wd"], js["r_out_rsun"], js["incl"], js["dist_pc"]))
                   for lm in x.lmdot])
    hot = x.f_disc * ud + x.f_nebular * un
    return x.set_index("transit_id"), pd.Series((hot / (hot + x.f_giant * ug)).values, index=x.transit_id.values)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only-ca", action="store_true", help="fit the Ca II windows only")
    ap.add_argument("--ca-half", type=float, default=1.0, help="half-width of the Ca II windows [nm]")
    ap.add_argument("--no-pni-mask", action="store_true", help="do not mask P14/P17/N I")
    ap.add_argument("--min-depth", type=float, default=0.03, help="use pixels with template depth above this")
    ap.add_argument("--nboot", type=int, default=2000)
    ap.add_argument("--decomps", default="", help="comma-separated xp_hotfrac tags to test instead of the default list")
    ap.add_argument("--tag", default="", help="output suffix for variants (the per-epoch CSV is written only without)")
    a = ap.parse_args()
    meta, rest, err = load_rest()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)      # edge pixels outside every shifted spectrum
        T = np.nanmedian(rest, 0)
    D = 1 - T
    sel = mask(a.only_ca, a.ca_half, not a.no_pni_mask) & (D > a.min_depth)
    sc = depth_scales(rest, err, D, sel)
    meta["depth_scale"], meta["depth_scale_err"] = sc[:, 0], sc[:, 1]
    rng = np.random.default_rng(3)
    rows = []
    base = None
    todo = {t: t for t in a.decomps.split(",")} if a.decomps else DECOMPS
    for tag, label in todo.items():
        p = HERE / f"results/xp_hotfrac_{tag}.csv"
        if tag.startswith("phys"):
            x, fs = phys_frac_rvs(tag)
            kinds = (("sed_846_870", fs),)
        elif p.exists():
            x = pd.read_csv(p).set_index("transit_id")
            kinds = (("sed_846_870", sed_frac_rvs(tag)), ("instr_f860", x.f_860))
        else:
            continue
        for kind, fser in kinds:
            if fser is None:
                continue
            j = meta.transit_id.isin(fser.index).values
            s, es = meta.depth_scale.values[j], meta.depth_scale_err.values[j]
            f = fser.loc[meta.transit_id.values[j]].values
            beta, A, tau = fit_beta(s, es, f)
            bb = []
            for _ in range(a.nboot):
                k = rng.integers(0, len(s), len(s))
                bb.append(fit_beta(s[k], es[k], f[k])[0])
            q = np.percentile(bb, [16, 50, 84])
            # regression dilution: noise in the predicted f (from transit pairs < 0.5 d apart; an upper limit, since
            # it includes any real flickering) attenuates the slope by lambda = var(signal) / var(observed)
            t = meta.jd.values[j]
            o = np.argsort(t)
            pr = np.where(np.diff(t[o]) < 0.5)[0]
            sig_f = float(np.std(f[o][pr + 1] - f[o][pr]) / np.sqrt(2))
            lam = max(1 - sig_f ** 2 / np.var(f), 0.1)
            rho, pv = spearmanr(s, x.loc[meta.transit_id.values[j], "f_hot"].values)
            rows.append({"tag": tag, "label": label, "f_kind": kind, "n": int(j.sum()),
                         "f_hot_G_median": float(x.f_hot.median()), "f_rvs_mean": float(np.mean(f)),
                         "f_rvs_range": [float(np.percentile(f, 5)), float(np.percentile(f, 95))],
                         "beta": beta, "beta_err": [float(q[2] - beta), float(beta - q[0])],
                         "sigma_f_pairs": sig_f, "reliability": float(lam), "beta_dilution_corrected": beta / lam,
                         "A": A, "tau_intrinsic": tau, "rho_s_vs_fhotG": float(rho), "p_s_vs_fhotG": float(pv)})
            if tag == "bb_E0.10" and kind == "sed_846_870":
                base = (j, f)
    suffix = f"_{a.tag}" if a.tag else ""
    if base is not None and not a.tag:
        j, f = base
        out = meta.loc[j, ["transit_id", "jd", "rv_used", "rv_from_orbit", "grvs_mag", "depth_scale",
                           "depth_scale_err"]].copy()
        out["f_rvs_baseline"] = f
        out["year"] = 2000 + (out.jd - 2451544.5) / 365.25
        out.to_csv(HERE / "results/rvs_veiling.csv", index=False)
    summ = {"n_epochs_rvs": len(meta), "n_rv_from_orbit": int(meta.rv_from_orbit.sum()), "n_pixels": int(sel.sum()),
            "only_ca": a.only_ca, "ca_half_nm": a.ca_half, "mask_pni": not a.no_pni_mask, "min_depth": a.min_depth,
            "depth_scale_range_5_95": np.percentile(meta.depth_scale, [5, 95]).round(3).tolist(),
            "depth_scale_median_err": float(np.median(meta.depth_scale_err)), "fits": rows}
    (HERE / f"results/rvs_veiling{suffix}.json").write_text(json.dumps(summ, indent=1))
    print({k: v for k, v in summ.items() if k != "fits"})
    for r in rows:
        print(f"{r['tag']:18s} {r['f_kind']:12s} n={r['n']:2d} fG={r['f_hot_G_median']:.3f} "
              f"f_rvs={r['f_rvs_mean']:.3f} beta={r['beta']:.2f} +{r['beta_err'][0]:.2f} -{r['beta_err'][1]:.2f} "
              f"corr={r['beta_dilution_corrected']:.2f} tau={r['tau_intrinsic']:.3f} rho={r['rho_s_vs_fhotG']:.2f} p={r['p_s_vs_fhotG']:.1e}")


if __name__ == "__main__":
    main()
