"""Figures for the XP hot-fraction measurement.

    python tcrb_paper/scripts/fig_xp.py [--tag baseline]
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import xp_hotfrac as X  # noqa: E402

HERE = X.HERE
ap = argparse.ArgumentParser()
ap.add_argument("--tag", default="baseline")
a = ap.parse_args()
res = pd.read_csv(HERE / f"results/xp_hotfrac_{a.tag}.csv")
import json  # noqa: E402
summ = json.loads((HERE / f"results/xp_hotfrac_{a.tag}.json").read_text())
fig_dir = HERE / "figures"
fig_dir.mkdir(exist_ok=True)

# --- Figure 1: hot fraction and G against time
fig, ax = plt.subplots(2, 1, figsize=(7, 5.2), sharex=True, gridspec_kw={"hspace": 0.05})
ax[0].plot(res.year, res.G, "k.", ms=3)
ax[0].invert_yaxis()
ax[0].set_ylabel("G (epoch)")
sc = ax[1].scatter(res.year, 100 * res.f_hot, c=res.closure, s=8, cmap="coolwarm", vmin=0.95, vmax=1.05)
yr = res.groupby(res.year.astype(int))
ax[1].errorbar(yr.year.mean(), 100 * yr.f_hot.median(), yerr=100 * yr.f_hot.std() / np.sqrt(yr.size()), fmt="s",
               color="k", ms=5, capsize=2, label="yearly median")
ax[1].set_ylabel("hot fraction of G light [%]")
ax[1].set_xlabel("year")
ax[1].legend(loc="upper right", fontsize=8)
cb = fig.colorbar(sc, ax=ax, pad=0.01, fraction=0.03)
cb.set_label("closure (giant + hot, G units)")
fig.savefig(fig_dir / f"xp_hotfrac_time_{a.tag}.png", dpi=150, bbox_inches="tight")

# --- Figure 2: example decompositions (a low-state and a high-state epoch)
D = HERE / "data"
xp_t = pd.read_parquet(D / "templates/xp_epoch.parquet")
xp_c = pd.read_parquet(D / "XpEpochSpectrumGoldenSample.parquet")
ph = pd.read_parquet(D / "templates/epoch_photometry.parquet")
giants = [int(s) for s in summ["giants"]]
mix = np.array([summ["giant_mix"][str(s)] for s in giants])
reg = pd.concat([X.regrid(xp_t[xp_t.source_id == s], X.gflux_map(ph, s)) for s in giants + X.HOT], ignore_index=True)
tpl = {s: X.template(reg, s)[0] for s in giants + X.HOT}
G = np.column_stack([tpl[s] for s in giants]) @ mix
Th = np.column_stack([tpl[s] for s in X.HOT])
tc = X.regrid(xp_c, X.gflux_map(ph, X.TCRB)).merge(res[["transit_id", "giant", "hot", "f_hot"]], on="transit_id")
nb = len(X.GRID["bp"])
picks = [tc.f_hot.idxmin(), (tc.f_hot - tc.f_hot.median()).abs().idxmin(), tc.f_hot.idxmax()]
fig, axs = plt.subplots(2, 3, figsize=(11, 5.5), sharex="col", gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05})
for col, k in enumerate(picks):
    r = tc.loc[k]
    sig = np.sqrt(r.e ** 2 + (summ["floor"] * np.abs(r.y)) ** 2)
    c, _ = X.fit(r.y, sig, np.column_stack([G, Th]))
    model = np.column_stack([G, Th]) @ c
    x = np.r_[X.GRID["bp"], X.GRID["rp"] + 60]
    for seg in (slice(0, nb), slice(nb, None)):
        axs[0, col].plot(x[seg], r.y[seg], "k-", lw=1.2, label="T CrB" if seg.start == 0 else None)
        axs[0, col].plot(x[seg], c[0] * G[seg], "r-", lw=1, label="giant" if seg.start == 0 else None)
        axs[0, col].plot(x[seg], Th[seg] @ c[1:], "b-", lw=1, label="hot (A-star templates)" if seg.start == 0 else None)
        axs[0, col].plot(x[seg], model[seg], "--", color="0.5", lw=1, label="sum" if seg.start == 0 else None)
        axs[1, col].plot(x[seg], 100 * (r.y[seg] - model[seg]) / r.y[seg], "k-", lw=1)
    yr = 2000 + (r.jd - 2451544.5) / 365.25
    axs[0, col].set_title(f"{yr:.2f}: hot fraction {100 * r.f_hot:.1f}%", fontsize=10)
    axs[0, col].set_yscale("log")
    axs[1, col].axhline(0, color="0.6", lw=0.5)
    axs[1, col].set_ylim(-30, 60)
    axs[1, col].set_xlabel("BP sample | RP sample + 60")
axs[0, 0].set_ylabel("flux / G flux (per sample)")
axs[1, 0].set_ylabel("resid. [%]")
axs[0, 0].legend(fontsize=7, loc="lower center")
fig.savefig(fig_dir / f"xp_decomposition_{a.tag}.png", dpi=150, bbox_inches="tight")
print("wrote", fig_dir)
