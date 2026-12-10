"""Figure: injection-recovery of the T CrB orbit in control-star abscissae (results/chrom_injection.csv).

    python tcrb_paper/scripts/fig_chrom_inject.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
df = pd.read_csv(HERE / "results/chrom_injection.csv")
fig, axs = plt.subplots(2, 3, figsize=(11, 5.5), sharex=True, sharey="row")
bins = np.arange(-35, 26, 1.0)
for r, mode in enumerate(("TCrB", "random")):
    for c, k in enumerate((0.0, 1.0, 2.0)):
        ax = axs[r, c]
        for order, col, lab in ((-1, "tab:red", "no chromatic terms"), (2, "tab:blue", "chromatic terms (quadratic in t)")):
            d = df[(df.Omega_mode == mode) & (df.chrom_scale == k) & (df.chrom_order == order)].di
            ax.hist(d, bins=bins, histtype="stepfilled", alpha=0.45, color=col, label=f"{lab}: {d.median():+.1f}°")
        ax.axvline(0, color="k", lw=0.8)
        ax.set_title(f"{'T CrB geometry' if mode == 'TCrB' else 'random Ω'}; injected Δν(t) × {k:g}", fontsize=9)
        ax.legend(fontsize=7, loc="upper left")
        if r == 1:
            ax.set_xlabel("recovered − injected i [deg]")
    axs[r, 0].set_ylabel("realisations")
fig.suptitle("Orbit (α = 0.485 mas, i = 55/62/69°) injected into 5 control stars; 100 noise draws each", fontsize=10)
fig.savefig(HERE / "figures/chrom_injection.png", dpi=150, bbox_inches="tight")
