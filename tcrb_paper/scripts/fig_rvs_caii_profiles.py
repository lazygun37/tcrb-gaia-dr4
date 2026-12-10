"""Diagnostic: stacked Ca II residual profiles (mean of the three lines, giant rest frame) for the epochs with the
highest hot-light fractions, compared with 2017-09-29 (7 Dec 2026). Uses results/rvs_caii_profiles.npz.

    PYTHONPATH=. python tcrb_paper/scripts/fig_rvs_caii_profiles.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]


def main():
    z = np.load(HERE / "results/rvs_caii_profiles.npz")
    d = pd.read_csv(HERE / "results/rvs_caii_epochs.csv")
    assert (d.transit_id.values == z["transit_id"]).all()
    v, prof = z["vgrid"], z["prof"]
    base = np.median(prof[(d.fhot < 0.2).values], axis=0)           # low-hot-fraction reference profile
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    top = d[d.dt_xp_d < 2].sort_values("fhot", ascending=False).head(8)
    for i, (k, r) in enumerate(top.iterrows()):
        ev = r.date == "2017-09-29"
        ax.plot(v, prof[k] - base, lw=1.6 if ev else 0.8, color="#D55E00" if ev else plt.cm.viridis(i / 8),
                label=f"{r.date}  $f_{{\\rm hot}}$ = {100 * r.fhot:.0f}%")
    ax.axvline(0, color="0.5", lw=0.5)
    ax.axhline(0, color="0.5", lw=0.5)
    ax.set_xlabel("velocity relative to the giant [km s$^{-1}$]")
    ax.set_ylabel("Ca II residual (mean of 3 lines)")
    ax.set_title("Ca II emission in the eight highest-$f_{\\rm hot}$ epochs", fontsize=8)
    ax.legend(fontsize=5.8, frameon=False, loc="upper left")
    fig.savefig(HERE / "figures/diag_rvs_caii_profiles.png", dpi=170, bbox_inches="tight")
    # peak velocities of the stacked excess for these epochs
    for k, r in top.iterrows():
        p = prof[k] - base
        pos = v > 0
        print(f"{r.date}  fhot {r.fhot:.3f}  red peak v {v[pos][np.argmax(p[pos])]:+4.0f} ({p[pos].max():.3f})  "
              f"blue peak v {v[~pos][np.argmax(p[~pos])]:+4.0f} ({p[~pos].max():.3f})  RV from orbit {r.rv_from_orbit}")
    print("wrote figures/diag_rvs_caii_profiles.png")


if __name__ == "__main__":
    main()
