"""Per-epoch Ca II triplet excess in T CrB's DR4 epoch RVS spectra (7 Dec 2026).

Checks a claim from another session: "a 4-5 sigma Ca II emission excess on 2017-09-29, with a red peak at about
+100 km/s". Each epoch spectrum is shifted to the giant's rest frame (rvs_veiling.load_rest) and modelled outside the
Ca II lines (and P14/P17/N I) as p0 + p1 (lambda - 858 nm) + p2 D, with D the median-spectrum line-depth profile,
i.e. a diluted copy of the median spectrum, as in the veiling test. The residual in the three Ca II lines (+-250
km/s around each, in the giant's frame) is then
  - integrated (equivalent-width excess, continuum units x km/s), with its formal error and a robust z-score over
    all epochs (the scatter between epochs, not the formal errors, is the relevant yardstick);
  - stacked in velocity over the three lines to locate any peak.

    PYTHONPATH=. python tcrb_paper/scripts/rvs_caii_epochs.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import rvs_veiling as V  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
VWIN = 250.0                      # km/s half-width of each Ca II window
VGRID = np.arange(-VWIN, VWIN + 1, 10.0)


def year(jd):
    return 2000 + (np.asarray(jd) - 2451544.5) / 365.25


def main():
    m, rest, err = V.load_rest()
    med = np.nanmedian(rest, axis=0)
    cont = np.nanpercentile(med, 95)
    D = 1 - med / cont                                     # depth profile of the median spectrum
    sel = V.mask()                                         # outside Ca II, P14/P17/N I
    x = V.LAM - 858.0
    rows, prof = [], []
    for k, (f, e) in enumerate(zip(rest, err)):
        g = sel & np.isfinite(f) & np.isfinite(e) & (e > 0)
        A = np.column_stack([np.ones(g.sum()), x[g], D[g]])
        p, *_ = np.linalg.lstsq(A / e[g, None], f[g] / e[g], rcond=None)
        model = p[0] + p[1] * x + p[2] * D
        c_k = p[0] + p[1] * x                               # local continuum of this epoch
        r = (f - model) / c_k                               # residual in continuum units
        re = e / c_k
        chi_out = float(np.sum(((f[g] - model[g]) / e[g]) ** 2) / (g.sum() - 3))
        ew, ewv, pr = 0.0, 0.0, []
        for lc in V.CA:
            v = (V.LAM / lc - 1) * V.C_KMS
            w = np.abs(v) <= VWIN
            ok = w & np.isfinite(r)
            dv = np.gradient(v)
            ew += float(np.sum(r[ok] * dv[ok]))
            ewv += float(np.sum((re[ok] * dv[ok]) ** 2))
            pr.append(np.interp(VGRID, v[ok], r[ok]))
        prof.append(np.mean(pr, axis=0))
        rows.append(dict(transit_id=int(m.transit_id.iloc[k]), jd=float(m.jd.iloc[k]), year=float(year(m.jd.iloc[k])),
                         date=str(pd.Timestamp(m.jd.iloc[k] - 2440587.5, unit="D").date()),
                         rv_used=float(m.rv_used.iloc[k]), rv_from_orbit=bool(m.rv_from_orbit.iloc[k]),
                         ew_excess_kms=ew, ew_err_kms=float(np.sqrt(ewv) * np.sqrt(max(1.0, chi_out))),
                         chi2r_outside=chi_out, dilution_p2=float(p[2] / p[0])))
    d = pd.DataFrame(rows)
    prof = np.array(prof)
    medv, mad = np.median(d.ew_excess_kms), 1.4826 * np.median(np.abs(d.ew_excess_kms - np.median(d.ew_excess_kms)))
    d["z_robust"] = (d.ew_excess_kms - medv) / mad
    d["z_formal"] = (d.ew_excess_kms - medv) / d.ew_err_kms
    # stacked-profile peak for each epoch (relative to the median epoch profile)
    pmed = np.median(prof, axis=0)
    dp = prof - pmed
    d["peak_v_kms"] = VGRID[np.argmax(dp, axis=1)]
    d["peak_excess"] = dp.max(axis=1)
    d.to_csv(HERE / "results/rvs_caii_epochs.csv", index=False)
    np.savez(HERE / "results/rvs_caii_profiles.npz", vgrid=VGRID, prof=prof, transit_id=d.transit_id.values)
    out = {"n": int(len(d)), "ew_median": float(medv), "ew_mad": float(mad),
           "top5": d.sort_values("z_robust", ascending=False).head(5)[
               ["date", "year", "ew_excess_kms", "ew_err_kms", "z_robust", "z_formal", "peak_v_kms", "rv_from_orbit"]
           ].round(3).to_dict("records")}
    t = d[d.date.str.startswith("2017-09")]
    out["2017-09 epochs"] = t[["date", "ew_excess_kms", "ew_err_kms", "z_robust", "z_formal", "peak_v_kms",
                               "rv_used", "rv_from_orbit"]].round(3).to_dict("records")
    (HERE / "results/rvs_caii_epochs.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
