"""Paper figure (revision): the component masses of T CrB.

The Gaia inclination and the mass function confine the masses to a narrow band (f(m)/sin^3 i); the angular diameter
of the Roche-lobe-filling giant (Norris et al. 2026, CHARA) selects a part of it (giant_radius.py). Published
solutions are shown for comparison.

    PYTHONPATH=. python tcrb_paper/scripts/fig_masses.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import figstyle as S  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
TAG = "xpfix_badrift5_fdxp_q"


def main():
    S.setup()
    import matplotlib.pyplot as plt
    F = pd.read_parquet(HERE / f"results/derived_{TAG}.parquet").f_over_sin3i.values
    g = json.loads((HERE / "results/giant_radius.json").read_text())
    q = np.linspace(0.1, 1.6, 400)                            # q = M_RG / M_WD; M_WD = F (1 + q)^2
    mr = np.linspace(0.35, 1.35, 200)
    # M_WD at each M_RG for percentiles of F: 1- and 2-sigma bands of the Gaia constraint
    c = {p: np.interp(mr, q * Fp * (1 + q) ** 2, Fp * (1 + q) ** 2) for p, Fp in
         zip((2.5, 16, 50, 84, 97.5), np.percentile(F, [2.5, 16, 50, 84, 97.5]))}
    fig, a = plt.subplots(figsize=(S.COL, 2.75))
    a.fill_between(mr, c[2.5], c[97.5], color=S.C["gaia"], alpha=0.18, lw=0)
    a.fill_between(mr, c[16], c[84], color=S.C["gaia"], alpha=0.35, lw=0, label=r"Gaia orbit (1, 2$\sigma$)")
    a.plot(mr, c[50], color=S.C["gaia"], lw=0.8)
    a.axhline(1.44, color="0.4", lw=0.7, ls=":")
    a.text(0.37, 1.447, "Chandrasekhar limit", fontsize=6, color="0.35", va="bottom")
    for name, col, mk, lab in (("H_all", "k", "s", r"$+$ CHARA diameter, $H$"), ("K_2023", "0.45", "o", r"$+$ CHARA diameter, $K$ (2023)")):
        x, y = g[name]["M_RG"], g[name]["M_WD"]
        a.errorbar(x[0], y[0], xerr=[[x[2]], [x[1]]], yerr=[[y[2]], [y[1]]], fmt=mk, ms=4, color=col, elinewidth=0.9, label=lab, zorder=5)
    # published solutions: (M_RG, err, M_WD, err)
    for x, ex, y, ey, col, mk, lab in ((0.69, 0.015, 1.37, 0.01, S.C["hermes"], "D", "Hinkle et al. (2025)"),
                                       (0.93, 0, 1.35, 0, S.C["tsu"], "^", "Munari et al. (2025)"),
                                       (0.7, 0.2, 1.2, 0.2, S.C["f00"], "v", "Belczyński+ (1998)"),
                                       (0.82, 0.14, 1.23, 0.10, S.C["aavso_v"], "P", "Bhattacharya+ (2026)")):
        a.errorbar(x, y, xerr=ex or None, yerr=ey or None, fmt=mk, ms=4, color=col, mfc="white", elinewidth=0.6, label=lab, zorder=4)
    a.set_xlim(0.35, 1.3)
    a.set_ylim(0.85, 1.78)
    a.set_xlabel(r"$M_{\rm RG}$ [M$_\odot$]")
    a.set_ylabel(r"$M_{\rm WD}$ [M$_\odot$]")
    a.legend(loc="upper left", fontsize=5.8, ncol=2, columnspacing=0.8, handletextpad=0.3)
    S.save(fig, "masses")


if __name__ == "__main__":
    main()
