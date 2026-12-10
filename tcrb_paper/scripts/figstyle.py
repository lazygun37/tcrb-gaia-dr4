"""Shared matplotlib style for the T CrB paper figures (MNRAS: column 3.32 in, page 6.97 in)."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

COL = 3.32
PAGE = 6.97
HERE = Path(__file__).resolve().parents[1]
FIG = HERE / "figures"
OVERLEAF_FIG = HERE / "overleaf" / "figures"

# data-set colours (colour-blind safe, Okabe-Ito based) used consistently across figures
C = {"gaia": "#D55E00", "hermes": "#0072B2", "tsu": "#009E73", "f00": "#CC79A7", "kg86": "#E69F00",
     "old": "#999999", "aavso_v": "#56B4E9", "aavso_b": "#0072B2", "asassn": "#999999",
     "giant": "#B2182B", "hot": "#2166AC", "model": "#222222"}


def setup():
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["Times New Roman", "Nimbus Roman", "STIXGeneral", "DejaVu Serif"],
        "mathtext.fontset": "stix", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5, "legend.frameon": False,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "xtick.minor.visible": True, "ytick.minor.visible": True, "axes.linewidth": 0.6,
        "lines.linewidth": 0.9, "lines.markersize": 3, "savefig.dpi": 300, "figure.dpi": 150,
        "savefig.bbox": "tight", "savefig.pad_inches": 0.02})


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"{name}.{ext}")
    if OVERLEAF_FIG.exists():
        fig.savefig(OVERLEAF_FIG / f"{name}.pdf")
    print("wrote", FIG / f"{name}.pdf")
