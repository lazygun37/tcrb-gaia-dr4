"""Figure: T CrB light curve with Gaia DR4 highlighted, and the hot-component fraction from the epoch XP spectra.

(a) the full AAVSO record (1866-today): visual estimates and V-band (CCD/PEP) nightly medians, with the 1866 and
    1946 eruptions and the DR4 window marked; the range of panel (b) is shaded grey. Dashed zoom lines connect the
    range shaded in one panel to the x limits of the panel below ((a) to (b), and the DR4 window in (b) to (c)).
(b) 2004-today: AAVSO B, V, I nightly medians and Gaia epoch G; the DR4 window is shaded. AAVSO I observer-nights
    whose V - I (against the nightly consensus V) differs by more than I_CLIP mag from that of the other observers
    within +-90 d (+-365 d if there are too few; median of the observers' medians) are dropped: a few observers' I data are offset by 0.4-1.2 mag
    (calibration problems), with no counterpart in their own V. ASAS-SN is not used: T CrB is near its saturation
    limit.
(c) the DR4 window: Gaia epoch BP, G, RP relative to their medians (offsets as labelled), AAVSO V aligned to BP.
(d) hot-component fraction of the G-band light from the forward-modelled XP decomposition (xp_physfit.py
    --disc-mode bb, E(B-V) = 0.10): total, blackbody continuum, nebular continuum + emission lines, yearly medians.

    python tcrb_paper/scripts/fig_lc.py
"""
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import figstyle as S  # noqa: E402

ROOT = S.HERE.parent
TCRB = 1220110705972528512
JD2YR = lambda jd: 2000 + (np.asarray(jd, float) - 2451544.5) / 365.25        # noqa: E731
DR4 = (2456863.5, 2458869.5)        # 2014 Jul 25 - 2020 Jan 20
I_CLIP = 0.35                       # [mag] V - I outlier threshold for the AAVSO I band


def aavso_raw():
    parts = []
    for f in sorted(glob.glob(str(ROOT / "lightcurves/raw/T_CrB/aavso_24*.txt"))):
        parts.append(pd.read_csv(f, sep="@@@", engine="python",
                                 usecols=["JD", "mag", "uncert", "band", "fainterThan", "obsType", "by"]))
    for f in sorted(glob.glob(str(ROOT / "lightcurves/raw/T_CrB/aavso_web*"))):        # manual download (CSV)
        w = pd.read_csv(f, low_memory=False)
        w = w.rename(columns={"Magnitude": "mag", "Uncertainty": "uncert", "Band": "band",
                              "Observer Type": "obsType", "Fainter Than": "fainterThan"})
        w["mag"] = w["mag"].astype(str)
        w["fainterThan"] = w["mag"].str.startswith("<").astype(int)
        w["mag"] = w["mag"].str.lstrip("<")
        parts.append(w[[c for c in ("JD", "mag", "uncert", "band", "fainterThan", "obsType", "by") if c in w]])
    a = pd.concat(parts, ignore_index=True)
    a["mag"] = pd.to_numeric(a["mag"], errors="coerce")
    a["JD"] = pd.to_numeric(a["JD"], errors="coerce")
    a = a[(a.fainterThan.astype(str) != "1") & a.mag.notna() & a.JD.notna()]
    a = a.drop_duplicates(subset=["JD", "mag", "band"])
    a["night"] = np.floor(a.JD - 0.5)
    return a


def nightly(a):
    return a.groupby(["band", "night"]).agg(JD=("JD", "mean"), mag=("mag", "median"), n=("mag", "size")).reset_index()


def history_visual(raw, jd_end=2453371.5, win=10.0, clip=1.0, nobs_keep=3):
    """Nightly medians of AAVSO visual estimates before 2005 (CCD V takes over; recent visual estimates of this red
    star are unreliable), dropping nights more than `clip` mag from the +-`win`-d running median of the nightly
    medians unless at least `nobs_keep` observers report that night (this keeps the eruptions)."""
    v = raw[(raw.band == "Vis.") & (raw.JD < jd_end)]
    n = v.groupby("night").agg(JD=("JD", "mean"), mag=("mag", "median"), nobs=("by", "nunique")).reset_index()
    jd, m = n.JD.values, n.mag.values
    ref = np.array([np.median(m[np.abs(jd - t) < win]) for t in jd])
    keep = (np.abs(m - ref) < clip) | (n.nobs.values >= nobs_keep)
    return n[keep], int((~keep).sum())


def clean_i(a):
    """Drop AAVSO I observer-nights with discrepant V - I (see module docstring). Returns kept rows, n dropped."""
    v = a[a.band == "V"].groupby("night").mag.median()
    i = a[a.band == "I"].groupby(["by", "night"]).agg(JD=("JD", "mean"), mag=("mag", "median")).reset_index()
    vn = v.reindex(i.night.values).to_numpy(copy=True)
    for k in (1, -1, 2, -2):                     # nearest night with V if none on the same night
        miss = np.isnan(vn)
        vn[miss] = v.reindex(i.night.values[miss] + k).values
    i["c"] = vn - i.mag.values
    i = i[np.isfinite(i.c)].reset_index(drop=True)
    bad = np.zeros(len(i), bool)
    by, jd, c = i.by.values, i.JD.values, i.c.values
    for j in range(len(i)):
        oth = by != by[j]
        for win in (90, 365):
            sel = oth & (np.abs(jd - jd[j]) < win)
            if sel.sum() >= 3:
                # reference colour: median over observers of each observer's median (observers weighted equally)
                ref = np.median(pd.Series(c[sel]).groupby(by[sel]).median().values)
                bad[j] = abs(c[j] - ref) > I_CLIP
                break
    keep = i[~bad]
    rows = a[a.band == "I"].merge(keep[["by", "night"]], on=["by", "night"])
    return rows, int(bad.sum()), len(i)


def main():
    raw = aavso_raw()
    inst = raw[raw.obsType.astype(str) != "Visual"]
    irows, nbad, ntot = clean_i(inst)
    print(f"AAVSO I: dropped {nbad} of {ntot} observer-nights with discrepant V - I")
    a = nightly(pd.concat([inst[inst.band != "I"], irows], ignore_index=True))
    hist_vis, nvis_bad = history_visual(raw)
    print(f"AAVSO visual (pre-2005): dropped {nvis_bad} isolated discrepant nights")
    hist_v = a[a.band == "V"]
    ph = pd.read_parquet(S.HERE / "data/templates/epoch_photometry.parquet")
    ph = ph[ph.source_id == TCRB]
    gt = 2455197.5 + ph.g_obs_time.astype(float).values
    gG = ph.g_mag.astype(float).values
    bpt, bp = 2455197.5 + ph.bp_obs_time.astype(float).values, ph.bp_mag.astype(float).values
    rpt, rp = 2455197.5 + ph.rp_obs_time.astype(float).values, ph.rp_mag.astype(float).values
    ok = gG < 9.6                     # one transit with failed photometry (G = 11.0)
    x = pd.read_csv(S.HERE / "results/xp_hotfrac_bb_E0.10.csv")        # forward-model baseline (xp_physfit --disc-mode bb)

    S.setup()
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(S.PAGE, 7.6))
    outer = fig.add_gridspec(3, 1, height_ratios=[1.0, 1.0, 1.55], hspace=0.27)
    axh = fig.add_subplot(outer[0])
    axa = fig.add_subplot(outer[1])
    bot = outer[2].subgridspec(2, 1, height_ratios=[1.3, 1.0], hspace=0.05)
    axb = fig.add_subplot(bot[0])
    axc = fig.add_subplot(bot[1], sharex=axb)

    # (a) the full AAVSO record
    axh.scatter(JD2YR(hist_vis.JD), hist_vis.mag, s=1.0, color="0.6", lw=0, label="AAVSO visual")
    axh.scatter(JD2YR(hist_v.JD), hist_v.mag, s=1.0, color=S.C["aavso_v"], lw=0, label="AAVSO $V$ (CCD)")
    xb = (2004.0, JD2YR(a.JD.max()) + 0.3)                     # range of panel (b)
    axh.axvspan(*xb, color="0.9", zorder=0)
    axh.axvspan(JD2YR(DR4[0]), JD2YR(DR4[1]), color="#FFE9C9", zorder=0)
    for xy, txt, lab in (((1866.6, 7.4), (1872, 5.0), "1866 eruption\n(decline only)"),
                         ((1946.2, 3.0), (1952, 3.0), "1946 eruption")):
        axh.annotate(lab, xy=xy, xytext=txt, fontsize=6.5, va="center",
                     arrowprops=dict(arrowstyle="-", lw=0.5, color="k", shrinkB=1))
    axh.text(JD2YR(sum(DR4) / 2), 5.0, "DR4", fontsize=6, color="#A65E00", ha="center", va="center", rotation=90)
    axh.set_ylim(11.8, 1.5)
    axh.set_xlim(1862, JD2YR(raw.JD.max()) + 2)
    axh.set_ylabel("magnitude")
    axh.legend(loc="lower left", bbox_to_anchor=(0.1, 0.02), ncol=2, fontsize=6, markerscale=4, handletextpad=0.2, columnspacing=0.8)
    axh.text(0.005, 0.95, "(a)", transform=axh.transAxes, va="top", fontsize=7.5)

    # (b) 2004 to today
    for band, col, lab in (("B", S.C["aavso_b"], "AAVSO $B$"), ("V", S.C["aavso_v"], "AAVSO $V$"),
                           ("I", "#882255", "AAVSO $I$")):
        d = a[a.band == band]
        axa.scatter(JD2YR(d.JD), d.mag, s=1.5, color=col, lw=0, label=lab)
    axa.scatter(JD2YR(gt[ok]), gG[ok], s=4, color=S.C["gaia"], lw=0, label="Gaia $G$", zorder=5)
    axa.axvspan(JD2YR(DR4[0]), JD2YR(DR4[1]), color="#FFE9C9", zorder=0)
    axa.text(JD2YR(DR4[0]) + 0.05, 0.96, "Gaia DR4", transform=axa.get_xaxis_transform(), fontsize=6.5,
             color="#A65E00", va="top")
    axa.set_ylim(13.4, 6.8)
    # regular AAVSO CCD B, V, I coverage starts in 2004 (earlier V is sparse); show up to the latest data
    axa.set_xlim(*xb)
    axa.set_ylabel("magnitude")
    axa.legend(loc="lower center", ncol=4, fontsize=6, markerscale=3, columnspacing=0.8, handletextpad=0.2)
    axa.text(0.005, 0.96, "(b)", transform=axa.transAxes, va="top", fontsize=7.5)

    # (b) DR4 window: Gaia BP, G, RP relative to their medians (offset), with AAVSO V aligned to BP
    d = a[(a.band == "V") & (a.JD > DR4[0] - 30) & (a.JD < DR4[1] + 30)]
    obp, orp = bp < 11.5, rp < 9.0
    mb, mg, mr, mv = np.median(bp[obp]), np.median(gG[ok]), np.median(rp[orp]), np.median(d.mag)
    axb.scatter(JD2YR(d.JD), d.mag - mv, s=1.5, color=S.C["aavso_v"], alpha=0.6, lw=0, label="AAVSO $V$")
    axb.scatter(JD2YR(bpt[obp]), bp[obp] - mb, s=5, color="#3B4CC0", lw=0, label=r"Gaia $G_{\rm BP}$")
    axb.scatter(JD2YR(gt[ok]), gG[ok] - mg - 0.7, s=5, color=S.C["gaia"], lw=0, label=r"Gaia $G\,-\,0.7$")
    axb.scatter(JD2YR(rpt[orp]), rp[orp] - mr - 1.3, s=5, color="#B40426", lw=0, label=r"Gaia $G_{\rm RP}\,-\,1.3$")
    axb.invert_yaxis()
    axb.set_ylabel(r"$\Delta$mag (median-subtracted)")
    axb.legend(loc="lower right", ncol=4, fontsize=6, markerscale=2, columnspacing=0.8, handletextpad=0.2)
    axb.text(0.005, 0.95, "(c)", transform=axb.transAxes, va="top", fontsize=7.5)
    plt.setp(axb.get_xticklabels(), visible=False)

    # (c) hot fraction (forward model, E(B-V) = 0.10): total, blackbody continuum, nebular continuum + emission lines
    yr = JD2YR(x.jd)
    lines = x[[c for c in x.columns if c.startswith("G_") and c not in ("G_continuum",)]].sum(1)
    axc.scatter(yr, 100 * x.f_hot, s=9, marker="o", color="k", lw=0, label="total", zorder=3)
    axc.scatter(yr, 100 * x.G_continuum / x.closure, s=10, marker="o", facecolors="none", edgecolors="#0072B2",
                lw=0.6, label="blackbody continuum", zorder=2)
    axc.scatter(yr, 100 * lines / x.closure, s=9, marker="^", color="#009E73", lw=0, label="nebular cont. + lines",
                zorder=2)
    g = x.groupby(np.floor(yr).astype(int))
    yy = g.apply(lambda t: JD2YR(t.jd).mean())
    axc.errorbar(yy, 100 * g.f_hot.median(), yerr=100 * g.f_hot.std() / np.sqrt(g.size()), fmt="s", ms=5,
                 mfc="#E69F00", mec="k", mew=0.6, ecolor="k", elinewidth=0.7, capsize=1.5,
                 label="yearly median (total)", zorder=4)
    axc.set_ylabel("fraction of $G$ light [%]")
    axc.set_xlabel("year")
    axc.set_ylim(0, 40)
    axc.legend(loc="upper right", fontsize=5.8, ncol=4, handletextpad=0.2, columnspacing=0.8, markerscale=1.3)
    axc.text(0.005, 0.93, "(d)", transform=axc.transAxes, va="top", fontsize=7.5)
    axb.set_xlim(JD2YR(DR4[0]) - 0.1, JD2YR(DR4[1]) + 0.1)

    # zoom marks: the range shaded in one panel connects to the x limits of the panel below
    from matplotlib.patches import ConnectionPatch
    for top, bottom, (x0, x1) in ((axh, axa, xb), (axa, axb, (JD2YR(DR4[0]), JD2YR(DR4[1])))):
        for xt, xf in ((x0, 0.0), (x1, 1.0)):
            fig.add_artist(ConnectionPatch(xyA=(xt, 0.0), coordsA=top.get_xaxis_transform(), xyB=(xf, 1.0),
                                           coordsB=bottom.transAxes, color="0.55", lw=0.6, ls=(0, (3, 2)),
                                           zorder=-1))
        for lab in top.get_xticklabels():                # keep the tick labels legible over the zoom lines
            lab.set_bbox(dict(facecolor="white", edgecolor="none", pad=0.6))
    S.save(fig, "lightcurve")


if __name__ == "__main__":
    main()
