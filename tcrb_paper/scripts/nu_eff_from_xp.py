"""Is the chromatic term really chromatic? Predict each transit's effective wavenumber from its XP decomposition and
test whether colour factor x (predicted Delta nu_eff) explains the astrometric residuals, with no free time function.

nu_eff,k = photon-weighted mean of 1/lambda [um^-1] over the BP + RP responses (Gaia's definition: Lindegren et al.
2021, Sect. 2.3, "weighted by the detected photon flux", computed from the BP and RP spectra), for the model SED of
epoch k (giant family at the fitted colour + blackbody + nebular continuum + emission lines, reddened; amplitudes =
the G-band fractions of the XP fit). The pipeline assumed a constant nu_eff = 1.3305 um^-1 for T CrB.
On the 52 family giants this reproduces Gaia's colour relation with slope 1.001 and rms 0.0012, offset +0.030; the
same offset (+0.031) appears for T CrB against its DR3 nu_eff_used over the DR2 window. The DR4 zero point is
uncertain at that level, so the joint fit (--chrom-xp) uses only the variations, with a free constant.
Writes results/nu_eff_xp_<xp_tag>.csv (transit_id, jd, nu_xp: uncorrected synthetic values) for joint_fit.py.

Models compared (orbit at the baseline best fit; 5 astrometric parameters, FoV offset, noise floors as baseline):
  none:       no chromatic term
  quadratic:  c_k (c0 + c1 tau + c2 tau^2)               [the paper's term]
  predicted:  c_k (b0 + b1 Delta nu_pred,k)               [2 parameters; b1 = +-1 if the spectra explain it]

    PYTHONPATH=. python tcrb_paper/scripts/nu_eff_from_xp.py [--xp-tag bb_E0.10]
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).parent))
import joint_fit as J  # noqa: E402
import xpfwd as F  # noqa: E402
from xp_fwdfit import HOT_LINES, KLAM  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
TAG = "fixP_chrom2_fdxp_fov"


def nu_eff_per_epoch(xp_tag):
    js = json.loads((HERE / f"results/xp_hotfrac_{xp_tag}.json").read_text())
    x = pd.read_csv(HERE / f"results/xp_hotfrac_{xp_tag}.csv")
    fam = np.load(HERE / "data/templates/giant_family.npz")
    red = 10 ** (-0.4 * js["E_BV_best"] * KLAM)
    pbf = np.loadtxt(HERE / "data/passbands/ExtPhotSystemDR4_v3.5.txt")
    resp = lambda col: np.interp(F.LAM, pbf[:, 0], np.clip(np.where(pbf[:, col] > 99, 0, pbf[:, col]), 0, None), left=0, right=0)
    P = resp(3) + resp(5)                                                # BP + RP photon responses
    lam_um = F.LAM / 1000.0
    c = js["giant_mix"]["family_c"]
    seds = {"f_giant": np.exp(np.array([np.polyval(fam["coef"][:, k], c) for k in range(len(F.LAM))])),
            "G_continuum": F.planck(js["T_hot_best"]) if js.get("disc_mode") == "bb" else F.disc(js["T_hot_best"], js["t_star"]),
            "G_nebular": F.nebular_h()}
    seds.update({f"G_{g}": F.line_group(g) for g in HOT_LINES})
    unit = {k: v * red / F.g_flux(v * red) for k, v in seds.items()}     # unit G flux (photon-weighted)
    w = F.LAM * P                                                        # photon weighting x BP+RP response
    nu = []
    for _, r in x.iterrows():
        s = sum(r[k] * u for k, u in unit.items() if k in r)
        nu.append(np.sum(s * w / lam_um) / np.sum(s * w))
    # also the giant alone and the hot continuum alone, for reference
    ref = {k: float(np.sum(unit[k] * w / lam_um) / np.sum(unit[k] * w)) for k in ("f_giant", "G_continuum")}
    return pd.Series(np.array(nu), index=x.transit_id.values), x.set_index("transit_id"), ref


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--xp-tag", default="bb_E0.10")
    a = ap.parse_args()
    nu, x, ref = nu_eff_per_epoch(a.xp_tag)
    pd.DataFrame({"transit_id": nu.index, "jd": x.loc[nu.index, "jd"].values, "nu_xp": nu.values}).to_csv(
        HERE / f"results/nu_eff_xp_{a.xp_tag}.csv", index=False)
    js = json.loads((HERE / f"results/joint_{TAG}.json").read_text())
    tr, rvd, _ = J.load(None)
    m = J.Model(tr, rvd, 1, fix_P=js["fix_P"], chrom=js["chrom"], fd_xp=js["fd_xp"], mu=js.get("mu", 0.34),
                fov_offset=js["fov_offset"], fov_floors=js["fov_floors"], free_lambda=js["free_lambda"])
    d = m.unpack([js["best_fit"][k] for k in m.names])
    cf = J.colour_factor(tr)
    nu_k = tr[["transit_id"]].merge(nu.rename("nu").reset_index().rename(columns={"index": "transit_id"}),
                                    on="transit_id", how="left").nu.to_numpy(copy=True)
    miss = ~np.isfinite(nu_k)
    nu_k[miss] = np.interp(m.t[miss], m.t[~miss], nu_k[~miss])      # transits without an XP epoch: interpolate
    dnu = nu_k - 1.3305
    y = m.w - m.orbit_w(d)
    s2 = m.sig ** 2 + m.floor2(d)
    tau = (m.t - J.T_ASTROM) / 365.25
    X5 = m.X5[:, :5]
    fovc = m.fov.astype(float)[:, None]
    designs = {"none": np.column_stack([X5, fovc]),
               "quadratic": np.column_stack([X5, fovc, cf, cf * tau, cf * tau ** 2]),
               "predicted": np.column_stack([X5, fovc, cf, cf * (dnu - dnu.mean())]),
               "predicted_only": np.column_stack([X5, fovc, cf * dnu])}
    out = {"xp_tag": a.xp_tag, "n_transits": int(len(y)), "n_interpolated": int(miss.sum()),
           "nu_eff_pred_mean": float(nu_k.mean()), "nu_eff_pred_range_5_95": np.percentile(nu_k, [5, 95]).tolist(),
           "nu_eff_pred_std": float(nu_k.std()), "nu_eff_giant_only": ref["f_giant"], "nu_eff_bb_only": ref["G_continuum"]}
    for k, X in designs.items():
        W = 1 / s2
        cov = np.linalg.inv(X.T @ (X * W[:, None]))
        c = cov @ (X.T @ (W * y))
        r = y - X @ c
        out[f"chi2_{k}"] = float(np.sum(r ** 2 * W))
        out[f"coef_{k}"] = [[float(c[j]), float(np.sqrt(cov[j, j]))] for j in range(6, X.shape[1])]
        if k == "none":
            out["rho_resid_none_vs_cf_dnu"] = float(spearmanr(r, cf * (dnu - dnu.mean()))[0])
            out["rho_resid_none_vs_cf"] = float(spearmanr(r, cf)[0])
    # the quadratic's Delta nu(t) vs the predicted one, at the transit times
    cq = out["coef_quadratic"]
    dnu_fit = cq[0][0] + cq[1][0] * tau + cq[2][0] * tau ** 2
    out["rho_fitted_vs_predicted_dnu"] = float(spearmanr(dnu_fit, dnu)[0])
    out["predicted_dnu_by_year"] = pd.Series(dnu).groupby(np.floor(2000 + (m.t - 2451544.5) / 365.25).astype(int)).mean().round(4).to_dict()
    out["fitted_dnu_by_year"] = pd.Series(dnu_fit).groupby(np.floor(2000 + (m.t - 2451544.5) / 365.25).astype(int)).mean().round(4).to_dict()
    (HERE / "results/nu_eff_from_xp.json").write_text(json.dumps(out, indent=1, default=str))
    print(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
