"""Diagnostic (not for the paper): what the 'lines' in the photocentre-orbit panel are.

Left: photocentre orbit with each transit drawn as its full along-scan constraint (a line perpendicular to the
scan direction, through model position + along-scan residual), the five large bursts highlighted and coloured
by field of view. Right: along-scan residuals within each burst against time, coloured by field of view.

    PYTHONPATH=. python tcrb_paper/scripts/fig_bursts_diag.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import figstyle as S  # noqa: E402
from joint_fit import T_REF, Model, load  # noqa: E402

from dr4triples.dayzero.epochfit import campbell_to_thiele_innes  # noqa: E402

FOVC = {0: "#E66100", 1: "#5D3A9B"}
FOVL = {0: "preceding FoV", 1: "following FoV"}


def main():
    js = json.loads((S.HERE / "results/joint_fixP_chrom2_fdxp.json").read_text())
    tr, rvd, _ = load(None)
    m = Model(tr, rvd, 1, fix_P=js["fix_P"], chrom=2, fd_xp=js["fd_xp"], mu=js["mu"])
    d = m.unpack([js["best_fit"][k] for k in m.names])
    c, *_ = m.lin5(d)
    res = m.w - m.X5 @ c - m.orbit_w(d)
    i = np.degrees(np.arccos(d["cosi"]))
    A, B, F, G = campbell_to_thiele_innes(d["alpha"], i, d["Omega"], d["omega"])
    t = tr.jd.values
    M = 2 * np.pi * (t - T_REF) / d["P"]
    ox, oy = m.scale * (B * np.cos(M) + G * np.sin(M)), m.scale * (A * np.cos(M) + F * np.sin(M))
    sp, cp = np.sin(tr.psi.values), np.cos(tr.psi.values)
    fov = (tr.transit_id.values.astype(np.int64) >> 15) & 1
    o = np.argsort(t)
    cl = np.empty(len(t), int)
    cl[o] = np.cumsum(np.r_[1, np.diff(t[o]) > 4])
    sizes = pd.Series(cl).value_counts()
    bursts = sorted(sizes[sizes >= 8].index, key=lambda k: t[cl == k].min())

    S.setup()
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(S.PAGE, 3.6))
    gs = fig.add_gridspec(len(bursts), 2, width_ratios=[1.1, 1.4], wspace=0.25, hspace=0.15)
    ax = fig.add_subplot(gs[:, 0])
    tt = T_REF + np.linspace(0, d["P"], 400)
    MM = 2 * np.pi * (tt - T_REF) / d["P"]
    ax.plot(B * np.cos(MM) + G * np.sin(MM), A * np.cos(MM) + F * np.sin(MM), "-", color="k", lw=0.8)
    L = 0.25
    inb = np.isin(cl, bursts)
    for k in np.where(~inb)[0]:
        x0, y0 = ox[k] + res[k] * sp[k], oy[k] + res[k] * cp[k]
        ax.plot([x0 - L * cp[k], x0 + L * cp[k]], [y0 + L * sp[k], y0 - L * sp[k]], "-", color="0.75", lw=0.3)
    for k in np.where(inb)[0]:
        x0, y0 = ox[k] + res[k] * sp[k], oy[k] + res[k] * cp[k]
        ax.plot([x0 - L * cp[k], x0 + L * cp[k]], [y0 + L * sp[k], y0 - L * sp[k]], "-", color=FOVC[fov[k]],
                lw=0.4, alpha=0.7)
        ax.plot(x0, y0, ".", color=FOVC[fov[k]], ms=2)
    ax.set_xlim(0.75, -0.75)
    ax.set_ylim(-0.75, 0.75)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$\Delta\alpha^*$ [mas]")
    ax.set_ylabel(r"$\Delta\delta$ [mas]")
    ax.set_title("each transit = a 1-D constraint line", fontsize=7.5)
    for f in (0, 1):
        ax.plot([], [], "-", color=FOVC[f], label=FOVL[f])
    ax.plot([], [], "-", color="0.75", label="other transits")
    ax.legend(loc="lower left", fontsize=6)
    for j, kcl in enumerate(bursts):
        a = fig.add_subplot(gs[j, 1])
        s = cl == kcl
        t0 = t[s].min()
        for f in (0, 1):
            q = s & (fov == f)
            a.errorbar((t[q] - t0) * 24, res[q], yerr=np.sqrt(m.sig[q] ** 2 + np.exp(2 * d["lns_ast"])), fmt="o",
                       ms=2.2, color=FOVC[f], elinewidth=0.4)
        a.axhline(0, color="0.6", lw=0.4)
        a.set_ylim(-0.3, 0.3)
        yr = 2000 + (t0 - 2451544.5) / 365.25
        a.text(0.99, 0.93, f"{yr:.2f}, n={s.sum()}, $\\psi$ range {np.ptp(np.degrees(tr.psi.values[s]) % 360):.0f}$^\\circ$",
               transform=a.transAxes, ha="right", va="top", fontsize=5.8)
        a.tick_params(labelsize=6)
        if j < len(bursts) - 1:
            plt.setp(a.get_xticklabels(), visible=False)
        if j == len(bursts) // 2:
            a.set_ylabel("AL residual [mas]")
    a.set_xlabel("hours since start of burst")
    fig.savefig(S.FIG / "diag_bursts.png")
    fig.savefig(S.FIG / "diag_bursts.pdf")
    print("wrote", S.FIG / "diag_bursts.png")


if __name__ == "__main__":
    main()
