"""Paper figure (revision, requested by the referee): the Ca II triplet emission of T CrB in the DR4 epoch RVS spectra.

(a) Emission strength (equivalent width of the residual flux, summed over the three lines) against the
    XP hot-light fraction of the same epoch.
(b) Velocity of the emission centroid relative to the systemic velocity against orbital phase, for the epochs with
    clear emission (small) and the means of the observing bursts (large), with the orbits of the giant (Gaia RVs) and
    the WD (-q K_RG, for the range of mass ratios of the paper).
(c) The double-peaked line profile of 2017 Sep 29, compared with the mean profile of all other epochs with clear
    emission; velocities are relative to the giant.

Inputs: results/rvs_caii_epochs.csv, rvs_caii_profiles.npz (rvs_caii_epochs.py), rvs_caii_centroid.py's columns.

    PYTHONPATH=. python tcrb_paper/scripts/fig_caii.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import figstyle as S  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
P, T_MAXV, T_FRONT = 227.5494, 2455427.51, 2455370.61     # period; giant's maximum velocity; giant in front [d, HJD]


def main():
    S.setup()
    import matplotlib.pyplot as plt
    js = json.loads((HERE / "results/joint_xpfix_badrift5_fdxp_q.json").read_text())["best_fit"]
    K = js["K"]
    d = pd.read_csv(HERE / "results/rvs_caii_epochs.csv")
    z = np.load(HERE / "results/rvs_caii_profiles.npz")
    vgrid, prof = z["vgrid"], z["prof"]
    base = np.median(prof[(d.fhot < 0.2).values], axis=0)  # low-state reference profile, as in rvs_caii_centroid.py
    vrg = K * np.cos(2 * np.pi * (d.jd.values - T_MAXV) / P)
    d["cb"] = d.centroid_kms + vrg                         # centroid relative to gamma
    d["phase"] = ((d.jd - T_FRONT) / P) % 1
    clear = (d.ew_excess_kms > 10) & np.isfinite(d.centroid_kms)
    s = d[clear].sort_values("jd").copy()   # time order is needed to find the bursts
    s["burst"] = np.cumsum(np.r_[0, np.diff(s.jd.values) > 5])      # new burst after a gap of > 5 d
    # burst means; phases within a burst differ by < 0.03, so a plain mean is safe unless a burst straddles phase 0
    b = s.groupby("burst").agg(phase=("phase", "mean"), cb=("cb", "mean"), sd=("cb", "std"), n=("cb", "size"))
    assert (s.groupby("burst").phase.agg(np.ptp) < 0.1).all()

    fig, ax = plt.subplots(1, 3, figsize=(S.PAGE, 2.25), gridspec_kw={"wspace": 0.32, "width_ratios": [1, 1.25, 1]})
    a = ax[0]
    a.errorbar(100 * d.fhot, d.ew_excess_kms, d.ew_err_kms, fmt="o", ms=2.5, color="0.55", elinewidth=0.5, zorder=1)
    a.plot(100 * d.fhot[clear], d.ew_excess_kms[clear], "o", ms=2.8, color=S.C["hot"], label="clear emission", zorder=3)
    e = d.date == "2017-09-29"
    a.plot(100 * d.fhot[e], d.ew_excess_kms[e], "o", ms=6, mfc="none", mec=S.C["gaia"], mew=1.0, label="2017 Sep 29", zorder=4)
    a.axhline(0, color="0.7", lw=0.5, zorder=0)
    a.set_xlabel(r"hot-light fraction $f_{\rm hot}$ [per cent]")
    a.set_ylabel(r"Ca$\,$II excess over median [km$\,$s$^{-1}$]")
    a.legend(loc="lower right", handletextpad=0.2)

    a = ax[1]
    x = np.linspace(-0.05, 1.05, 300)
    vr = K * np.cos(2 * np.pi * (x * P + T_FRONT - T_MAXV) / P)
    a.plot(x, vr, color=S.C["giant"], label="giant")
    a.fill_between(x, -0.60 * vr, -0.78 * vr, color=S.C["hot"], alpha=0.35, lw=0, label="WD")
    a.axhline(0, color="0.7", lw=0.5, zorder=0)
    a.plot(s.phase, s.cb, "o", ms=2, color="0.6")
    a.errorbar(b.phase, b.cb, b.sd / np.sqrt(b.n), fmt="s", ms=4, color="k", elinewidth=0.7, label=r"Ca$\,$II (bursts)")
    m = s.date == "2017-09-29"
    a.plot(s.phase[m].mean(), s.cb[m].mean(), "o", ms=8, mfc="none", mec=S.C["gaia"], mew=1.0)
    f = json.loads((HERE / "results/caii_phase.json").read_text())["EW>10, |v|<200"]     # free-phase sinusoid
    a.plot(x, f["offset"] + f["amp"] * np.cos(2 * np.pi * (x - f["phase_max"])), color="k", lw=0.8, ls="--")
    a.set_xlim(0, 1)
    a.set_ylim(-38, 98)
    a.set_xlabel("orbital phase (0: giant in front)")
    a.set_ylabel(r"velocity $- \gamma$ [km$\,$s$^{-1}$]")
    a.legend(loc="upper center", ncol=3, columnspacing=1.0, handlelength=1.4)

    a = ax[2]
    dp = 100 * (prof - base)
    a.plot(vgrid, dp[(clear & ~e).values].mean(axis=0), color="0.55", label="other epochs")
    a.plot(vgrid, dp[e.values].mean(axis=0), color=S.C["gaia"], label="2017 Sep 29")
    a.axhline(0, color="0.7", lw=0.5, zorder=0)
    vw = -(1 + 0.70) * vrg[e.values].mean()
    a.axvline(vw, color=S.C["hot"], ls="--", lw=0.8, label="WD")
    a.axvline(0, color=S.C["giant"], ls=":", lw=0.8, label="giant")
    a.set_xlim(-250, 250)
    a.set_ylim(-4, top=1.6 * dp[e.values].mean(axis=0).max())
    a.set_xlabel(r"velocity from giant [km$\,$s$^{-1}$]")
    a.set_ylabel("excess flux [per cent of continuum]")
    a.legend(loc="upper left", ncol=2, columnspacing=0.8, handlelength=1.4, fontsize=6)
    for k, a in zip("abc", ax):
        a.text(0.03, 0.97 if k == "a" else 0.03, f"({k})", transform=a.transAxes, va="top" if k == "a" else "bottom")
    print("WD expected velocity on 2017-09-29:", round(vw, 1), "; clear epochs", int(clear.sum()), "bursts", len(b),
          "; r(EW, fhot) =", round(float(np.corrcoef(d.ew_excess_kms, d.fhot)[0, 1]), 3), "n =", len(d))
    S.save(fig, "caii")


if __name__ == "__main__":
    main()
