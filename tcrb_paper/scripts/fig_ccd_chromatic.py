"""Diagnostic figure: the chromatic shift Delta nu = nu_used - nu_true measured three ways (post-freeze, 6 Dec 2026).
  - within each transit, from the slope of the CCD centroids against colour_factor_al (ccd_chromatic.py)
  - predicted from the epoch XP spectra (nu_eff_from_xp.py), on Gaia's scale (zero point 0.030)
  - the joint fit's colour-factor quadratic (model 3: XP variation + c0 + c1 tau + c2 tau^2)

    PYTHONPATH=. python tcrb_paper/scripts/fig_ccd_chromatic.py
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import joint_fit as J  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
d = pd.read_csv(HERE / "results/ccd_chromatic.csv")
xp = pd.read_csv(HERE / "results/nu_eff_xp_bb_E0.10.csv")
d = d.merge(xp[["transit_id", "nu_xp"]], on="transit_id", how="left")
m = ~np.isfinite(d.nu_xp)
d.loc[m, "nu_xp"] = np.interp(d.jd[m], xp.jd, xp.nu_xp)
yr = lambda jd: 2000 + (jd - 2451544.5) / 365.25
d["year"] = yr(d.jd)
d["e"] = d.dnu_err * np.sqrt(1.4125)
fig, ax = plt.subplots(figsize=(7.2, 4.2))
ax.errorbar(d.year, d.dnu, d.e, fmt="o", ms=2.5, color="0.75", lw=0.6, zorder=1, label="within-transit slope (per transit)")
bins = np.arange(2014.75, 2020.26, 0.5)
idx = np.digitize(d.year, bins)
for k in np.unique(idx):
    g = d[idx == k]
    if len(g) < 4:
        continue
    w = 1 / g.e ** 2
    ax.errorbar(np.average(g.year, weights=w), np.sum(w * g.dnu) / w.sum(), 1 / np.sqrt(w.sum()), fmt="o", color="k",
                ms=5, zorder=3, label="within-transit, half-year means" if k == idx.min() else None)
o = np.argsort(d.year)
ax.plot(d.year.values[o], (1.3305 - (d.nu_xp - 0.030)).values[o], color="C0", lw=1.5, zorder=2,
        label="XP prediction (Gaia scale), no free parameters")
js = json.loads((HERE / "results/joint_chromxp2_fdxp_fov.json").read_text())
c = [v[0] for v in js["chrom_coef_bestfit"][:3]]
t = np.linspace(d.jd.min(), d.jd.max(), 300)
tau = (t - J.T_ASTROM) / 365.25
ax.plot(yr(t), c[0] + c[1] * tau + c[2] * tau ** 2, color="C3", lw=1.5, ls="--",
        label="joint fit: colour-factor quadratic (model 3, excl. XP part)")
ax.axhline(0, color="0.5", lw=0.5)
ax.set_xlabel("year")
ax.set_ylabel(r"$\Delta\nu_{\rm eff} = \nu_{\rm used}-\nu_{\rm true}$  [$\mu$m$^{-1}$]")
ax.set_ylim(-0.15, 0.2)
ax.legend(fontsize=7.5, loc="upper left")
fig.tight_layout()
fig.savefig(HERE / "figures/diag_ccd_chromatic.png", dpi=160)
print("wrote figures/diag_ccd_chromatic.png")
