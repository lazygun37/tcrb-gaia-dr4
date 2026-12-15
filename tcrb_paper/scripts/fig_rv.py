"""Figure: T CrB radial velocities, Gaia DR4 epoch RVS against the literature (Hinkle+25 compilation).

Folded on P = 227.5494 d with phase 0 at the giant's inferior conjunction (giant in front of the WD), which is
Hinkle+25's T_conj - P/2. Their T_conj (HJD 2455029.0) is called "RG in front" in their text, but in their RV model
RV = gamma - K sin(2 pi (t - T_conj)/P) the giant's velocity falls through gamma at T_conj, i.e. the giant is then at
its farthest point, behind the WD. Our own fit agrees (giant in front at omega + M = 270 deg, 0.501 cycles from
their T_conj).
The model is the Gaia-only fit (K, gamma from the baseline joint fit). Each literature set is shifted by its own
mean offset from that model (fitted, printed), so only shapes are compared.

    PYTHONPATH=. python tcrb_paper/scripts/fig_rv.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import figstyle as S  # noqa: E402

P = 227.5494
T_CONJ = 2455029.0 - P / 2  # giant in front: Hinkle+25 T_conj (giant behind, see docstring) minus P/2
T_MAXV = 2455427.51         # maximum velocity (Hinkle+25 RV-only orbit)
SETS = [  # code, label, colour, marker, size, zorder
    ("S49", "Sanford (1949)", S.C["old"], "v", 6, 1),
    ("K58", "Kraft (1958)", S.C["old"], "^", 6, 1),
    ("KG8", "Kenyon & Garcia (1986)", S.C["kg86"], "s", 6, 2),
    ("F00", "Fekel et al. (2000)", S.C["f00"], "D", 6, 2),
    ("P25", "HERMES (Planquart et al. 2025)", S.C["hermes"], "o", 7, 3),
    ("H25", "TSU (Hinkle et al. 2025)", S.C["tsu"], "o", 7, 3),
]


def main():
    js = json.loads((S.HERE / "results/joint_xpfix_badrift5_fdxp_q.json").read_text())
    K, gam = js["best_fit"]["K"], js["best_fit"]["gamma0"]
    s_rv = np.exp(js["best_fit"]["lns_rv"])
    model = lambda t: gam + K * np.cos(2 * np.pi * (t - T_MAXV) / P)          # noqa: E731
    ph = lambda t: ((t - T_CONJ) / P) % 1.0                                    # noqa: E731

    g = pd.read_parquet(S.HERE / "data/RvsEpochParametersSingle.parquet")
    g = g[g.rv_validity_flag]
    gt = 2455197.5 + g.obs_time_rv.values
    gv = g.radial_velocity.values.astype(float)
    ge = np.hypot(g.radial_velocity_error.values.astype(float), s_rv)
    h = pd.read_csv(S.HERE / "data/hinkle2025_rv.csv")

    S.setup()
    import matplotlib.pyplot as plt
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(S.COL, 3.9), sharex=True,
                                  gridspec_kw={"height_ratios": [2.2, 1.0], "hspace": 0.05})
    xx = np.linspace(-0.1, 1.1, 400)
    tt = T_CONJ + xx * P
    ax.plot(xx, model(tt), "-", color=S.C["model"], lw=0.8, zorder=5)
    for code, lab, col, mk, sz, z in SETS:
        d = h[h.src == code]
        off = np.average(d.rv - model(d.hjd), weights=np.maximum(d.weight, 1e-3))
        print(f"{code}: n={len(d)}, offset from Gaia model {off:+.2f} km/s, rms {np.std(d.rv - off - model(d.hjd)):.2f}")
        for shift in (0, 1, -1):
            x = ph(d.hjd) + shift
            sel = (x > -0.1) & (x < 1.1)
            kw = dict(marker=mk, s=sz, color=col, lw=0, alpha=0.8 if code in ("P25", "H25") else 0.6, zorder=z)
            ax.scatter(x[sel], (d.rv - off)[sel], label=lab if shift == 0 else None, **kw)
            axr.scatter(x[sel], (d.rv - off - model(d.hjd))[sel], **kw)
    print(f"Gaia: n={len(gv)}, rms {np.std(gv - model(gt)):.2f}")
    for shift in (0, 1, -1):
        x = ph(gt) + shift
        sel = (x > -0.1) & (x < 1.1)
        ax.errorbar(x[sel], gv[sel], yerr=ge[sel], fmt="o", ms=2.6, mfc=S.C["gaia"], mec="k", mew=0.25,
                    ecolor=S.C["gaia"], elinewidth=0.5, zorder=6, label="Gaia DR4 RVS" if shift == 0 else None)
        axr.errorbar(x[sel], (gv - model(gt))[sel], yerr=ge[sel], fmt="o", ms=2.6, mfc=S.C["gaia"], mec="k",
                     mew=0.25, ecolor=S.C["gaia"], elinewidth=0.5, zorder=6)
    for a in (ax, axr):
        a.axvspan(-0.1, 0.0, color="0.93", zorder=0)
        a.axvspan(1.0, 1.1, color="0.93", zorder=0)
    ax.set_xlim(-0.1, 1.1)
    ax.set_ylabel(r"RV [km s$^{-1}$]")
    axr.set_ylabel(r"O$-$C [km s$^{-1}$]")
    axr.set_xlabel("orbital phase (0 = giant in front)")
    axr.axhline(0, color=S.C["model"], lw=0.5)
    axr.set_ylim(-4, 4)
    # phase 0 = giant in front: RV rises through gamma at 0, peaks at 0.25 and dips at 0.75, so the lower left and
    # upper right of the panel are empty
    ax.legend(loc="lower left", bbox_to_anchor=(0.09, 0.0), fontsize=5.6, ncol=1, handletextpad=0.3, borderaxespad=0.3)
    ax.text(0.98, 0.95, rf"Gaia: $K_\mathrm{{RG}}={K:.2f}$ km s$^{{-1}}$", transform=ax.transAxes, ha="right", va="top",
            fontsize=6.5)
    S.save(fig, "rv")


if __name__ == "__main__":
    main()
