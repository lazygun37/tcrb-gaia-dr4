"""Cross-checks of the chromatic term (6 Dec 2026, after the freeze).

1. Gaia's own chromatic treatment for T CrB's catalogue solution is a single-star fit with one constant colour
   parameter (pseudocolour 1.2927 +- 0.0027 um^-1, against nu_eff_used = 1.3305). Refit that six-parameter model
   (position, proper motion, parallax, constant Delta nu_eff x colour factor) to our per-transit abscissae, with and
   without our orbit subtracted, and compare the constant with the catalogue's pseudocolour - nu_eff_used.
2. EG And (BP-RP 2.26, as red as T CrB's 2.31): chromatic coefficients c0, c1, c2 (Delta nu_eff = c0 + c1 tau +
   c2 tau^2) and their errors at its best-fit orbit, to see whether a T CrB-like time-dependent term is excluded.

    PYTHONPATH=. python tcrb_paper/scripts/chromatic_crosscheck.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import joint_fit as J  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
TAG = "fixP_chrom2_fdxp_fov"


def wls_with_floor(X, y, sig, fov=None):
    """Weighted LSQ with a noise floor set so that chi2/dof = 1 (one floor, or one per FoV)."""
    s2 = np.zeros_like(sig)
    for _ in range(50):
        w = 1 / (sig ** 2 + s2)
        cov = np.linalg.inv(X.T @ (X * w[:, None]))
        c = cov @ (X.T @ (w * y))
        r = y - X @ c
        groups = [np.ones(len(y), bool)] if fov is None else [~fov, fov]
        new = s2.copy()
        for g in groups:
            ex = np.mean(r[g] ** 2 - sig[g] ** 2) * len(y) / (len(y) - X.shape[1])
            new[g] = max(ex, 0.0)
        if np.allclose(new, s2, rtol=1e-6, atol=1e-10):
            break
        s2 = new
    chi2 = float(np.sum(r ** 2 / (sig ** 2 + s2)))
    return c, np.sqrt(np.diag(cov)), chi2, np.sqrt(np.unique(s2))


def tcrb():
    js = json.loads((HERE / f"results/joint_{TAG}.json").read_text())
    tr, rvd, _ = J.load(None)
    m = J.Model(tr, rvd, 1, fix_P=js["fix_P"], chrom=js["chrom"], fd_xp=js["fd_xp"], mu=js.get("mu", 0.34),
                fov_offset=js["fov_offset"], fov_floors=js["fov_floors"], free_lambda=js["free_lambda"])
    d = m.unpack([js["best_fit"][k] for k in m.names])
    cf = J.colour_factor(tr)
    X5 = m.X5[:, :5]
    out = {}
    g = pd.read_parquet(HERE / "data/catalogue_scan/GaiaSource.parquet").iloc[0]
    out["catalogue_pseudocolour_minus_nu_used"] = float(g.pseudocolour - g.nu_eff_used_in_astrometry)
    out["catalogue_pseudocolour_error"] = float(g.pseudocolour_error)
    for lab, y in (("single_star", m.w), ("orbit_subtracted", m.w - m.orbit_w(d))):
        X = np.column_stack([X5, cf])
        c, e, chi2, fl = wls_with_floor(X, y, m.sig)
        out[f"{lab}_const_dnu"] = [float(c[5]), float(e[5])]
        out[f"{lab}_floor_mas"] = fl.tolist()
        Xq = np.column_stack([X5, cf, cf * (m.t - J.T_ASTROM) / 365.25, cf * ((m.t - J.T_ASTROM) / 365.25) ** 2])
        cq, eq, chi2q, flq = wls_with_floor(Xq, y, m.sig)
        out[f"{lab}_quadratic_c012"] = [[float(a), float(b)] for a, b in zip(cq[5:], eq[5:])]
        tau = (m.t - J.T_ASTROM) / 365.25
        out[f"{lab}_quadratic_mean_dnu_over_transits"] = float(np.mean(cq[5] + cq[6] * tau + cq[7] * tau ** 2))
    # the baseline's own conditional coefficients (orbit, FoV terms and floors as fitted)
    c, cov, *_ = m.lin5(d)
    out["baseline_c012"] = [[float(c[k]), float(np.sqrt(cov[k, k]))] for k in (5, 6, 7)]
    tau = (m.t - J.T_ASTROM) / 365.25
    out["baseline_mean_dnu_over_transits"] = float(np.mean(c[5] + c[6] * tau + c[7] * tau ** 2))
    return out


def egand():
    import control_egand as CE
    tr, rvd, g = CE.load()
    cf = tr.cf.values
    J.colour_factor = lambda t: cf
    m = J.Model(tr, rvd, 1, fix_P=482.57, chrom=2, fov_offset=True, fov_floors=True, P_range=(400.0, 560.0))
    bf = CE.best_fit(m)
    d = m.unpack(bf.x)
    c, cov, *_ = m.lin5(d)
    tau = (m.t - J.T_ASTROM) / 365.25
    return {"bp_rp": float(g.bp_rp), "phot_g_mean_mag": float(g.phot_g_mean_mag), "n_transits": int(len(tr)),
            "c012": [[float(c[k]), float(np.sqrt(cov[k, k]))] for k in (5, 6, 7)],
            "tau_range": [float(tau.min()), float(tau.max())], "cf_median_abs": float(np.median(np.abs(cf))),
            "cf_std": float(np.std(cf))}


def main():
    out = {"tcrb": tcrb(), "egand": egand()}
    t, e = out["tcrb"]["baseline_c012"], out["egand"]["c012"]
    # is EG And consistent with T CrB's time-dependent coefficients (c1, c2)?
    out["egand_vs_tcrb_sigma_c1_c2"] = [float((e[k][0] - t[k][0]) / np.hypot(e[k][1], t[k][1])) for k in (1, 2)]
    out["egand_c1_c2_sigma_from_zero"] = [float(e[k][0] / e[k][1]) for k in (1, 2)]
    (HERE / "results/chromatic_crosscheck.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
