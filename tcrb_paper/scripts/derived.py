"""Derived quantities for the paper from a joint-fit chain (results/derived_<tag>.parquet).

- orbit and astrometric quantities (alpha, i, Omega, parallax, K, f(m), f/sin^3 i)
- photocentre shortfall (1 - f_d) a = a_giant - alpha/plx, and with the XP hot fraction the separation a and
  M_tot = a^3 / P^2 (a mass-independent consistency check)
- the lever arm of the hot light in units of a_giant (lambda), from the size of the orbit and, for free-lambda fits,
  from its response to f_hot, compared with the value expected if all the hot light came from the WD
- M_WD for assumed giant masses, and the giant mass needed for M_WD = 1.37 Msun

    python tcrb_paper/scripts/derived.py [--tag xpfix_badrift5_fdxp_q] [--fhot 0.202 --fhot-err 0.020]
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import norm

HERE = Path(__file__).resolve().parents[1]
# DR4 tentative parallax bias for T CrB (gaia_source.tentative_parallax_bias; Lindegren et al. 2026):
# corrected parallax = parallax - Z. It applies equally to the orbit-fit parallax (same transits, magnitude, colour).
PLX_BIAS_Z = -0.055751553840295065


def pc(x):
    q = np.percentile(x, [16, 50, 84])
    return [float(q[1]), float(q[2] - q[1]), float(q[1] - q[0])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="xpfix_badrift5_fdxp_q")
    # XP blackbody baseline (xp_physfit.py --disc-mode bb, E(B-V) = 0.10): f_hot and its split are read from
    # results/xp_hotfrac_<xp-tag>.json; the error is dominated by giant-to-giant template differences
    # (giant_systematics.py) plus reddening
    ap.add_argument("--xp-tag", default="bb_E0.10")
    ap.add_argument("--fhot", type=float, default=None, help="default: flux-weighted f_hot of --xp-tag")
    ap.add_argument("--fhot-err", type=float, default=0.020)
    a = ap.parse_args()
    xj = json.loads((HERE / f"results/xp_hotfrac_{a.xp_tag}.json").read_text())
    if a.fhot is None:
        a.fhot = xj["f_hot_flux_weighted"]
    comp = xj["hot_components_median_G_fraction"]
    fcont, fneb = comp["continuum"], sum(v for k, v in comp.items() if k != "continuum")
    d = pd.read_parquet(HERE / f"results/derived_{a.tag}.parquet")
    rng = np.random.default_rng(11)
    n = len(d)
    P_yr = d.P_d.values / 365.25
    # zero-point-corrected parallax and the quantities that depend on it
    d = d.copy()
    d["plx_mas_raw"] = d.plx_mas
    d["plx_mas"] = d.plx_mas - PLX_BIAS_Z
    d["a_phot_AU"] = d.alpha_mas / d.plx_mas
    d["dA_AU"] = d.a_giant_AU - d.a_phot_AU
    d["dist_pc"] = 1000.0 / d.plx_mas
    out = {"xp_tag": a.xp_tag, "fhot_adopted": a.fhot, "fcont": fcont, "fneb": fneb, "plx_bias_Z_mas": PLX_BIAS_Z, "plx_mas_raw": pc(d.plx_mas_raw), "dist_pc": pc(d.dist_pc)}
    out.update({k: pc(d[k]) for k in ("alpha_mas", "i_deg", "Omega_deg", "omega_deg", "plx_mas", "K_kms", "f_m",
                                 "f_over_sin3i", "a1sini_AU", "a_giant_AU", "a_phot_AU", "dA_AU", "s_ast_mas")})
    if "s_ast1_mas" in d:
        out["s_ast1_mas"] = pc(d.s_ast1_mas)
    fh = rng.normal(a.fhot, a.fhot_err, n)
    sep = d.dA_AU.values / fh
    out["a_AU_from_xp"] = pc(sep)
    # photocentre shortfall predicted for different locations of the nebular + line light (lever-arm scenarios),
    # for the literature total mass range (a from Kepler's law) and the forward-model component fractions; the
    # fractions carry the relative f_hot error. Tension = (pred - observed) / (sigma_pred^2 + sigma_obs^2)^0.5
    # fcont, fneb: blackbody; nebular continuum + lines (median G fractions of the XP fit, read above)
    scale = fh / a.fhot
    sig_obs = 0.5 * np.diff(np.percentile(d.dA_AU, [16, 84]))[0]
    for Mtot in (2.06, 2.28):
        aa = (Mtot * P_yr ** 2) ** (1 / 3)
        for name, arm_neb in (("all_at_WD", aa), ("neb_at_CoM", d.a_giant_AU.values), ("neb_at_giant", 0.0)):
            pred = scale * (fcont * aa + fneb * arm_neb)
            sig_pred = 0.5 * np.diff(np.percentile(pred, [16, 84]))[0]
            out[f"dA_pred_{name}_Mtot{Mtot}"] = pc(pred)
            out[f"tension_sigma_{name}_Mtot{Mtot}"] = float((np.median(pred) - np.median(d.dA_AU)) /
                                                           np.hypot(sig_pred, sig_obs))
    # lever arm in units of a_giant, lambda (WD: M_tot / M_WD; centre of mass: 1; giant: 0), measured two ways:
    # (i) from the size of the orbit (mean shortfall dA = lambda <f_hot> a_giant; needs the absolute f_hot) and
    # (ii) from the response of the orbit to the epoch-to-epoch changes of f_hot (free-lambda fit; relative f_hot only)
    js = json.loads((HERE / f"results/joint_{a.tag}.json").read_text())
    f_ast = 1 - js["fd_mean"]                       # mean f_hot over the astrometric transits
    lam_size = d.dA_AU.values / (f_ast * (fh / a.fhot) * d.a_giant_AU.values)
    out["fhot_mean_astrometric_transits"] = f_ast
    out["lambda_size"] = pc(lam_size)
    if "lam" in d:
        lam_resp = d.lam.values
        out["lambda_response"] = pc(lam_resp)
        out["corr_lambda_alpha"] = float(np.corrcoef(lam_resp, d.alpha_mas)[0, 1])
        s1 = 0.5 * np.diff(np.percentile(lam_resp, [16, 84]))[0]
        s2 = 0.5 * np.diff(np.percentile(lam_size, [16, 84]))[0]
        w1, w2 = s1 ** -2, s2 ** -2
        lc = (w1 * np.median(lam_resp) + w2 * np.median(lam_size)) / (w1 + w2)
        out["lambda_combined"] = [float(lc), float((w1 + w2) ** -0.5)]   # Gaussian combination: NOT used (revision)
        # revision (15 Dec 2026, external audit): exact posterior statements instead of Gaussian combinations
        out["corr_lambda_size_response"] = float(np.corrcoef(lam_size, lam_resp)[0, 1])
        out["lambda_size_minus_response"] = pc(lam_size - lam_resp)
        out["P(lambda_size<lambda_response)"] = float(np.mean(lam_size < lam_resp))
    out["Mtot_from_xp"] = pc(sep ** 3 / P_yr ** 2)
    out["P(Mtot_from_xp>2)"] = float(np.mean(sep ** 3 / P_yr ** 2 > 2.0))
    for Mtot in (2.06, 2.28):
        out[f"dA_pred_Mtot{Mtot}"] = pc(((Mtot * P_yr ** 2) ** (1 / 3)) * fh)
    s3 = np.sin(np.radians(d.i_deg.values)) ** 3
    f = d.f_m.values
    idx = rng.choice(n, min(n, 4000), replace=False)
    for Mrg in (0.69, 0.93, 1.12):
        mwd = np.array([brentq(lambda mm: mm ** 3 * s3[j] / (mm + Mrg) ** 2 - f[j], 0.2, 6) for j in idx])
        out[f"M_WD_for_M_RG_{Mrg}"] = pc(mwd)
        out[f"P(M_WD>1.30)_M_RG_{Mrg}"] = float(np.mean(mwd > 1.30))
        # exact tail probability that each lambda reaches the all-WD value, sample by sample
        lw_s = (mwd + Mrg) / mwd
        for k, lv in (("size", lam_size), ("response", d.lam.values if "lam" in d else None)):
            if lv is not None:
                pt = float(np.mean(lv[idx] >= lw_s))
                out[f"P(lambda_{k}>=lambda_WD)_M_RG_{Mrg}"] = pt
                out[f"sigma_exact_lambda_{k}_below_WD_M_RG_{Mrg}"] = float(norm.isf(max(pt, 1 / len(idx))))
    out["M_RG_needed_for_M_WD_1.37"] = pc(np.sqrt(1.37 ** 3 * s3[idx] / f[idx]) - 1.37)
    # lambda expected if all hot light came from the WD, and the significance of each measurement against it
    for Mrg in (0.69, 0.93, 1.12):
        mw = out[f"M_WD_for_M_RG_{Mrg}"][0]
        lw = (mw + Mrg) / mw
        out[f"lambda_WD_M_RG_{Mrg}"] = lw
        for k in ("lambda_size", "lambda_response"):
            if k in out:
                m_, up, dn = out[k]
                out[f"sigma_{k}_below_WD_M_RG_{Mrg}"] = float((lw - m_) / up)
        if "lambda_combined" in out:
            out[f"sigma_combined_below_WD_M_RG_{Mrg}"] = float((lw - out["lambda_combined"][0]) / out["lambda_combined"][1])
    if js.get("fov_offset"):
        out["fov_offset_bestfit_mas"] = js["chrom_coef_bestfit"][-1]
    (HERE / f"results/derived_summary_{a.tag}.json").write_text(json.dumps(out, indent=1))
    for k, v in out.items():
        if isinstance(v, list) and len(v) == 3:
            print(f"{k:32s} {v[0]:.4g} +{v[1]:.2g} -{v[2]:.2g}")
        else:
            print(f"{k:32s} {v}")


if __name__ == "__main__":
    main()
