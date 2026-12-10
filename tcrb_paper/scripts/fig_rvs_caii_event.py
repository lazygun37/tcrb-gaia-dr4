"""Diagnostic figure: the 2017-09-29 RVS spectra of T CrB in context (7 Dec 2026).

(a) Light curve during DR4: AAVSO B, V nightly medians and Gaia epoch G; 2017-09-03 and 2017-09-29 marked.
(b) Hot-light fraction (XP) and Ca II triplet excess (RVS) against time.
(c) RVS spectra in the giant's rest frame, each divided by its fitted continuum: the median spectrum, 2017-09-03 and
    2017-09-29 (mean of its two transits), with the Ca II lines shaded; below, data minus the diluted-median model.
(d) Ca II excess against hot-light fraction, with the two dates highlighted.

    PYTHONPATH=. python tcrb_paper/scripts/fig_rvs_caii_event.py
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import fig_lc as LC  # noqa: E402
import joint_fit as J  # noqa: E402
import rvs_veiling as V  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
yr = lambda jd: 2000 + (np.asarray(jd, float) - 2451544.5) / 365.25  # noqa: E731
EV, PRE = "2017-09-29", "2017-09-03"


def normalised():
    m, rest, err = V.load_rest()
    med = np.nanmedian(rest, axis=0)
    D = 1 - med / np.nanpercentile(med, 95)
    sel = V.mask()
    x = V.LAM - 858.0
    norm, resid = [], []
    for f, e in zip(rest, err):
        g = sel & np.isfinite(f) & np.isfinite(e) & (e > 0)
        A = np.column_stack([np.ones(g.sum()), x[g], D[g]])
        p, *_ = np.linalg.lstsq(A / e[g, None], f[g] / e[g], rcond=None)
        c = p[0] + p[1] * x
        norm.append(f / c)
        resid.append((f - (c + p[2] * D)) / c)
    dates = [str(pd.Timestamp(j - 2440587.5, unit="D").date()) for j in m.jd]
    return np.array(dates), np.array(norm), np.array(resid), 1 - D


def main():
    plt.rcParams.update({"font.size": 8})
    d = pd.read_csv(HERE / "results/rvs_caii_epochs.csv")
    xp = pd.read_csv(HERE / "results/xp_hotfrac_bb_E0.10.csv")
    jd_ev = d.loc[d.date == EV, "jd"].mean()
    jd_pre = d.loc[d.date == PRE, "jd"].mean()
    fig = plt.figure(figsize=(7.2, 8.4))
    gs = fig.add_gridspec(4, 2, height_ratios=[1.0, 0.8, 1.3, 0.55], hspace=0.45, wspace=0.28)

    # (a) light curve
    a = fig.add_subplot(gs[0, :])
    nl = LC.nightly(LC.aavso_raw())
    for band, col in (("B", "#0072B2"), ("V", "#56B4E9")):
        s = nl[(nl.band == band) & (nl.JD > 2456800) & (nl.JD < 2459000)]
        a.scatter(yr(s.JD), s.mag, s=2, color=col, lw=0, label=f"AAVSO {band}")
    tr, _, _ = J.load(None)
    a.scatter(yr(tr.jd), tr.G, s=4, color="#D55E00", lw=0, label="Gaia G (epoch)")
    for jd, ls, lab in ((jd_pre, ":", PRE), (jd_ev, "-", EV)):
        a.axvline(yr(jd), color="k", ls=ls, lw=0.8)
        a.text(yr(jd) + 0.02, 0.04, lab, transform=a.get_xaxis_transform(), fontsize=6.5, rotation=90, va="bottom")
    a.invert_yaxis()
    a.set_ylabel("magnitude")
    a.set_xlim(2014.6, 2020.2)
    a.legend(fontsize=6.5, loc="lower left", ncol=3, frameon=False)
    a.set_title("(a) light curve during DR4", fontsize=8, loc="left")

    # (b) hot fraction and Ca II excess
    b = fig.add_subplot(gs[1, :], sharex=a)
    b.plot(yr(xp.jd), 100 * xp.f_hot, ".", ms=3, color="#2166AC", label="hot-light fraction $f_{\\rm hot}$ (XP) [%]")
    b2 = b.twinx()
    b2.plot(d.year, d.ew_excess_kms, "o", ms=2.5, mfc="none", color="#882255", label="Ca II excess (RVS) [km s$^{-1}$]")
    for jd, ls in ((jd_pre, ":"), (jd_ev, "-")):
        b.axvline(yr(jd), color="k", ls=ls, lw=0.8)
    b.set_ylabel("$f_{\\rm hot}$ [%]", color="#2166AC")
    b2.set_ylabel("Ca II excess [km s$^{-1}$]", color="#882255")
    h1, l1 = b.get_legend_handles_labels()
    h2, l2 = b2.get_legend_handles_labels()
    b.legend(h1 + h2, l1 + l2, fontsize=6.5, loc="upper right", frameon=False)
    b.set_title("(b) the Ca II emission follows the hot component", fontsize=8, loc="left")
    b.set_xlabel("year")

    # (c) spectra
    dates, norm, resid, medn = normalised()
    c = fig.add_subplot(gs[2, :])
    r = fig.add_subplot(gs[3, :], sharex=c)
    for lc in V.CA:
        for ax in (c, r):
            ax.axvspan(lc * (1 - 250 / V.C_KMS), lc * (1 + 250 / V.C_KMS), color="0.88", lw=0)
    c.plot(V.LAM, medn, color="0.5", lw=1.0, label="median of 89 epochs (diluted model)")
    for lab, col, off in ((PRE, "#0072B2", 0.0), (EV, "#D55E00", 0.0)):
        k = dates == lab
        c.plot(V.LAM, np.nanmean(norm[k], axis=0) + off, color=col, lw=0.8, label=f"{lab} ({k.sum()} transit{'s' if k.sum() > 1 else ''})")
        r.plot(V.LAM, np.nanmean(resid[k], axis=0), color=col, lw=0.8)
    r.axhline(0, color="0.5", lw=0.5)
    c.set_ylabel("flux / continuum")
    c.legend(fontsize=6.5, loc="lower left", frameon=False)
    c.set_title("(c) RVS spectra in the giant's rest frame; Ca II triplet shaded ($\\pm$250 km s$^{-1}$)", fontsize=8, loc="left")
    r.set_ylabel("data $-$ model")
    r.set_xlabel("wavelength [nm]")
    c.set_xlim(846.5, 869.8)
    r.set_ylim(-0.12, 0.2)
    fig.savefig(HERE / "figures/diag_rvs_caii_2017.png", dpi=170, bbox_inches="tight")
    print("wrote figures/diag_rvs_caii_2017.png")

    # (d) separate small figure: Ca II excess vs f_hot
    f2, ax = plt.subplots(figsize=(3.6, 2.8))
    ok = d.dt_xp_d < 2
    ax.scatter(100 * d.fhot[ok], d.ew_excess_kms[ok], s=8, color="0.55", lw=0, label="all epochs")
    xx = np.linspace(9, 31, 10)
    k = np.polyfit(d.fhot[ok], d.ew_excess_kms[ok], 1)
    ax.plot(xx, np.polyval(k, xx / 100), color="k", lw=0.8, label="linear fit")
    for lab, col in ((PRE, "#0072B2"), (EV, "#D55E00")):
        s = d.date == lab
        ax.scatter(100 * d.fhot[s], d.ew_excess_kms[s], s=28, color=col, lw=0, label=lab)
    ax.set_xlabel("hot-light fraction $f_{\\rm hot}$ [%]")
    ax.set_ylabel("Ca II excess [km s$^{-1}$]")
    ax.legend(fontsize=6.5, frameon=False, loc="upper left")
    ax.set_title(f"(d) Ca II excess vs hot fraction ($r$ = {np.corrcoef(d.fhot[ok], d.ew_excess_kms[ok])[0, 1]:.2f})", fontsize=8)
    f2.savefig(HERE / "figures/diag_rvs_caii_vs_fhot.png", dpi=170, bbox_inches="tight")
    print("wrote figures/diag_rvs_caii_vs_fhot.png")


if __name__ == "__main__":
    main()
