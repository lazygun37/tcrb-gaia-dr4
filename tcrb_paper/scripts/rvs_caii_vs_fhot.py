"""Is any epoch's Ca II excess anomalous given its hot-light fraction? (7 Dec 2026)

Ca II filling-in strengthens with the hot component (veiling test). Regress the per-epoch Ca II excess
(rvs_caii_epochs.py) on f_hot from the nearest XP epoch (within 2 d) and look at the residuals, robustly scaled.

    PYTHONPATH=. python tcrb_paper/scripts/rvs_caii_vs_fhot.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]


def main():
    d = pd.read_csv(HERE / "results/rvs_caii_epochs.csv")
    x = pd.read_csv(HERE / "results/xp_hotfrac_bb_E0.10.csv").sort_values("jd")
    j = np.searchsorted(x.jd.values, d.jd.values).clip(1, len(x) - 1)
    near = np.where(np.abs(x.jd.values[j] - d.jd.values) < np.abs(x.jd.values[j - 1] - d.jd.values), j, j - 1)
    d["fhot"] = x.f_hot.values[near]
    d["dt_xp_d"] = np.abs(x.jd.values[near] - d.jd.values)
    ok = d.dt_xp_d < 2
    A = np.column_stack([np.ones(ok.sum()), d.fhot[ok]])
    c, *_ = np.linalg.lstsq(A, d.ew_excess_kms[ok], rcond=None)
    d["ew_pred"] = c[0] + c[1] * d.fhot
    d["resid"] = d.ew_excess_kms - d.ew_pred
    mad = 1.4826 * np.median(np.abs(d.resid[ok] - np.median(d.resid[ok])))
    d["z_resid"] = d.resid / mad
    r = float(np.corrcoef(d.fhot[ok], d.ew_excess_kms[ok])[0, 1])
    out = {"n_with_xp": int(ok.sum()), "corr_fhot_ew": r, "slope_kms_per_unit_fhot": float(c[1]),
           "resid_mad": float(mad),
           "top5_resid": d[ok].sort_values("z_resid", ascending=False).head(5)[
               ["date", "fhot", "ew_excess_kms", "ew_pred", "z_resid"]].round(3).to_dict("records"),
           "2017-09": d[d.date.str.startswith("2017-09")][["date", "fhot", "dt_xp_d", "ew_excess_kms", "ew_pred",
                                                           "z_resid"]].round(3).to_dict("records")}
    d.to_csv(HERE / "results/rvs_caii_epochs.csv", index=False)
    (HERE / "results/rvs_caii_vs_fhot.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
