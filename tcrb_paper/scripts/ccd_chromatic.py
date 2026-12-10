"""Within-transit test of the chromatic term (6 Dec 2026, post-freeze).

A chromatic error shifts each CCD's along-scan centroid by colour_factor_al[j] x Delta nu (Delta nu = nu_used -
nu_true, the joint fit's sign), and colour_factor_al varies by several mas/um^-1 across the AF CCDs of one transit.
The slope of centroid_pos_al against colour_factor_al within each transit therefore measures Delta nu for that
transit, independently of the orbit, the five astrometric parameters and any time function. A non-chromatic
along-scan error that is common to all CCDs does not enter the slope.

Also: how colour_factor_al depends on CCD strip position, field of view, gate and AC position.

    PYTHONPATH=. python tcrb_paper/scripts/ccd_chromatic.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import joint_fit as J  # noqa: E402

HERE = Path(__file__).resolve().parents[1]


def per_transit_slopes():
    tr, _, _ = J.load(None)
    ea = pd.read_parquet(HERE / "data/EpochAstrometryGoldenSample.parquet").set_index("transit_id")
    rows = []
    for tid, jd in zip(tr.transit_id.values, tr.jd.values):
        e = ea.loc[tid]
        u = np.asarray(e.used_by_agis_al, bool)
        x = np.asarray(e.centroid_pos_al, float)[u]
        s = np.asarray(e.centroid_pos_error_al, float)[u]
        c = np.asarray(e.colour_factor_al, float)[u]
        g = np.asarray(e.gates)[u]
        idx = np.arange(len(u))[u]
        w = 1 / s ** 2
        X = np.column_stack([np.ones_like(c), c])
        A = X.T @ (X * w[:, None])
        cov = np.linalg.inv(A)
        b = cov @ (X.T @ (w * x))
        r = x - X @ b
        dof = len(x) - 2
        chi2 = float(r @ (r * w))
        rows.append(dict(transit_id=tid, jd=jd, n=len(x), dnu=b[1], dnu_err=np.sqrt(cov[1, 1]),
                         chi2r=chi2 / dof if dof > 0 else np.nan, cf_wmean=np.sum(w * c) / w.sum(),
                         cf_mean=c.mean(), cf_spread=c.max() - c.min(), cf_first=c[0], cf_last=c[-1],
                         gate=int(np.median(g)), fov=int((int(tid) >> 15) & 1), ac=float(np.median(np.asarray(e.mu, float)[u])),
                         g_mag=float(e.g_mag), first_ccd=int(idx[0]), last_ccd=int(idx[-1])))
    return pd.DataFrame(rows)


def main():
    d = per_transit_slopes()
    d["year"] = 2000 + (d.jd - 2451544.5) / 365.25
    tau = (d.jd - J.T_ASTROM) / 365.25
    out = {"n": len(d), "median_chi2r_within": float(d.chi2r.median()),
           "median_cf_spread": float(d.cf_spread.median()), "median_dnu_err": float(d.dnu_err.median())}
    # inflate errors by the within-transit reduced chi2 (median) so the year means are honest
    infl = np.sqrt(max(1.0, out["median_chi2r_within"]))
    d["dnu_err_i"] = d.dnu_err * infl
    w = 1 / d.dnu_err_i ** 2
    out["dnu_wmean"] = [float(np.sum(w * d.dnu) / w.sum()), float(1 / np.sqrt(w.sum()))]
    by = []
    for y, g in d.groupby(np.floor(d.year).astype(int)):
        ww = 1 / g.dnu_err_i ** 2
        by.append([int(y), int(len(g)), float(np.sum(ww * g.dnu) / ww.sum()), float(1 / np.sqrt(ww.sum()))])
    out["dnu_by_year"] = by
    # chi2 of constant vs quadratic in time for the per-transit slopes
    for k in (0, 1, 2):
        X = np.column_stack([tau ** j for j in range(k + 1)])
        A = X.T @ (X * w.values[:, None]); cov = np.linalg.inv(A); c = cov @ (X.T @ (w.values * d.dnu.values))
        r = d.dnu.values - X @ c
        out[f"poly{k}"] = {"coef": [[float(a), float(np.sqrt(cov[j, j]))] for j, a in enumerate(c)], "chi2": float(r @ (r * w.values)), "dof": int(len(d) - k - 1)}
    # what colour_factor_al depends on
    out["cf_by_gate"] = d.groupby("gate").cf_wmean.agg(["count", "median"]).round(3).reset_index().values.tolist()
    out["cf_by_fov"] = d.groupby("fov").cf_wmean.agg(["count", "median"]).round(3).reset_index().values.tolist()
    out["cf_unweighted_vs_weighted_rms"] = float(np.std(d.cf_mean - d.cf_wmean))
    d.to_csv(HERE / "results/ccd_chromatic.csv", index=False)
    (HERE / "results/ccd_chromatic.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
