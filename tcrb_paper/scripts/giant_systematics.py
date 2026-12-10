"""Giant-template systematics of the XP hot-light fraction (blackbody baseline).

The baseline uses the mean SED of the nearby-giant family at the fitted colour. Real giants of the same colour
differ from that mean (log-flux rms ~4%). To propagate this, the baseline fit is repeated with each family giant
within 0.25 mag of T CrB's colour as the template: its own SED, shifted along the family relation to the trial
colour (xp_physfit.py --giant-star), so that the colour stays free but the star's individual features are kept.
Each fit is also tested against the RVS veiling (rvs_veiling.py), and an RVS-weighted mean is formed with weights
exp(-(beta - 1)^2 / 2 sigma_beta^2). XP chi2 is not used for weighting: the fits are model-limited (reduced
chi2 ~ 10) and the scaled chi2 differences would select a single star on details unrelated to the hot light.

Inputs (run first):
    for each family star with |BP-RP - 2.8| < 0.25:
        PYTHONPATH=. python tcrb_paper/scripts/xp_physfit.py --disc-mode bb --E 0.10 \
            --tgrid 5000,6000,7000,8000,9000,10000,12000,15000,20000 --giant-star <source_id> --tag bb10_star<source_id>
    PYTHONPATH=. python tcrb_paper/scripts/rvs_veiling.py --decomps <the bb10_star tags> --tag starsbb10
Then:
    python tcrb_paper/scripts/giant_systematics.py
"""
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--prefix", default="bb10_star", help="tag prefix of the single-giant fits")
    ap.add_argument("--veil-tag", default="starsbb10", help="rvs_veiling.py --tag of their veiling fits")
    ap.add_argument("--base", default="bb_E0.10", help="family-mean baseline tag")
    a = ap.parse_args()
    stars = pd.read_csv(HERE / "data/templates/giant_family_stars.csv").set_index("source_id")
    veil = {r["tag"]: r for r in json.loads((HERE / f"results/rvs_veiling_{a.veil_tag}.json").read_text())["fits"]
            if r["f_kind"] == "sed_846_870"}
    rows = []
    for f in sorted(glob.glob(str(HERE / f"results/xp_hotfrac_{a.prefix}*.json"))):
        j = json.loads(Path(f).read_text())
        sid = j["giant_mix"]["star"]
        v = veil[j["tag"]]
        sb = 0.5 * sum(v["beta_err"])
        rows.append(dict(source_id=sid, star=stars.loc[sid, "main_id"], sp_type=stars.loc[sid, "sp_type"],
                         c_star=float(stars.loc[sid, "c"]), c_fit=j["c_best"], T_bb=j["T_hot_best"],
                         chi2_per_pix=j["chi2_per_pix"], f_hot=j["f_hot_flux_weighted"],
                         R_proj_rsun=j["R_proj_rsun_pc"][1], beta=v["beta"], beta_sig=sb,
                         w_rvs=float(np.exp(-0.5 * ((v["beta"] - 1) / sb) ** 2))))
    r = pd.DataFrame(rows).sort_values("f_hot")
    w = r.w_rvs / r.w_rvs.sum()
    mw = float(np.sum(w * r.f_hot))
    out = {"n_templates": len(r), "f_hot_median": float(r.f_hot.median()),
           "f_hot_16_84": np.percentile(r.f_hot, [16, 84]).round(4).tolist(),
           "f_hot_range": [float(r.f_hot.min()), float(r.f_hot.max())], "f_hot_std": float(r.f_hot.std()),
           "f_hot_rvs_weighted": mw, "f_hot_rvs_weighted_sd": float(np.sqrt(np.sum(w * (r.f_hot - mw) ** 2))),
           "T_bb_range": [int(r.T_bb.min()), int(r.T_bb.max())],
           "R_proj_range": [float(r.R_proj_rsun.min()), float(r.R_proj_rsun.max())],
           "family_mean": json.loads((HERE / f"results/xp_hotfrac_{a.base}.json").read_text())["f_hot_flux_weighted"],
           "templates": r.round(4).to_dict(orient="records")}
    (HERE / f"results/giant_systematics_{a.base}.json").write_text(json.dumps(out, indent=1))
    print(r.drop(columns="source_id").round(3).to_string(index=False))
    print({k: v for k, v in out.items() if k != "templates"})


if __name__ == "__main__":
    main()
