"""Explanatory figures for the co-author tutorial (tcrb_paper/tutorial/). Uses the current baseline outputs
(post-freeze: XP chromatic shift + field-of-view drift, E(B-V) = 0.10); writes PNGs next to this script and does not
touch the paper's figures. The paper's own PNGs are copied in separately (see the tutorial README note in index.html).

    PYTHONPATH=. python tcrb_paper/tutorial/make_figures.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
sys.path.insert(0, str(PAPER / "scripts"))
import figstyle as S  # noqa: E402
import joint_fit as J  # noqa: E402
from derived import PLX_BIAS_Z  # noqa: E402

TAG = "xpfix_badrift5_fdxp_q"
XP_TAG = "bb_E0.10"
OUT = HERE
P_ORB = 227.5494


def yr(jd):
    return 2000 + (np.asarray(jd, float) - 2451544.5) / 365.25


def save(fig, name):
    fig.savefig(OUT / f"{name}.png", dpi=200, facecolor="white")
    print("wrote", OUT / f"{name}.png")


def baseline_model():
    js = json.loads((PAPER / f"results/joint_{TAG}.json").read_text())
    tr, rvd, _ = J.load(None)
    m = J.model_from_json(js, tr, rvd)
    d = m.unpack([js["best_fit"][k] for k in m.names])
    return js, tr, m, d


def fig_abscissa(plt):
    js, tr, m, d = baseline_model()
    c, *_ = m.lin5(d)
    s2 = m.sig ** 2 + m.floor2(d)
    five = m.X5[:, :5] @ c[:5]
    syst = m.X5[:, 5:] @ c[5:]
    orb = m.orbit_w(d)
    dv = pd.read_parquet(PAPER / f"results/derived_{TAG}.parquet")
    t_front = float(np.median(dv.T_maxvel_HJD)) - P_ORB / 4
    ph = ((m.t - t_front) / P_ORB) % 1
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [1.0, 1.25], "wspace": 0.3})
    a = ax[0]
    a.errorbar(yr(m.t), m.w, yerr=np.sqrt(s2), fmt="o", ms=2.2, color="k", elinewidth=0.4, label="measured $w_k$")
    a.plot(yr(m.t), five + syst + orb, "o", ms=3.5, mfc="none", mec=S.C["gaia"], mew=0.6, label="full model")
    a.set_xlabel("year")
    a.set_ylabel("along-scan abscissa $w_k$ [mas]")
    a.set_title("(a) raw abscissae: position, proper motion, parallax", fontsize=7.5)
    a.legend(loc="best")
    b = ax[1]
    y = m.w - five - syst
    b.axhline(0, color="0.7", lw=0.5)
    b.errorbar(ph, y, yerr=np.sqrt(s2), fmt="o", ms=2.2, color="k", elinewidth=0.4, label="data minus all non-orbital terms")
    b.plot(ph, orb, "o", ms=3.5, mfc="none", mec=S.C["hot"], mew=0.6, label="orbit model (same transits)")
    b.set_xlabel("orbital phase (0 = giant in front of WD)")
    b.set_ylabel("orbital displacement along scan [mas]")
    b.set_title("(b) the orbital signal: about $\\pm0.5$ mas, seen in 1D", fontsize=7.5)
    b.legend(loc="upper center", fontsize=6, ncol=2, bbox_to_anchor=(0.5, 1.0))
    b.set_ylim(-0.8, 0.85)
    b.set_xlim(0, 1)
    save(fig, "fig_abscissa")
    plt.close(fig)


def fig_xp_raw(plt):
    from xp_fwdfit import u2lam
    xp = pd.read_parquet(PAPER / "data/XpEpochSpectrumGoldenSample.parquet")
    hf = pd.read_csv(PAPER / f"results/xp_hotfrac_{XP_TAG}.csv").set_index("transit_id")
    xp = xp[xp.transit_id.isin(hf.index)].copy()
    xp["f_hot"] = hf.loc[xp.transit_id, "f_hot"].values
    def clean(row):
        f = np.asarray(row["bp_flux"], float)
        return f[-1] < 0.05 * f.max()                  # no edge artefact in the last BP sample
    xp = xp[xp.apply(clean, axis=1)]
    lo = xp.loc[(xp.f_hot - xp.f_hot.quantile(0.03)).abs().idxmin()]
    hi = xp.loc[(xp.f_hot - xp.f_hot.quantile(0.97)).abs().idxmin()]
    keep = {"bp": slice(11, 56), "rp": slice(4, 56)}
    fig, ax = plt.subplots(2, 2, figsize=(7.2, 3.6), sharex="col", gridspec_kw={"height_ratios": [2, 1], "hspace": 0.08,
                                                                               "wspace": 0.25})
    for j, band in enumerate(("bp", "rp")):
        a, r = ax[0, j], ax[1, j]
        tot = {}
        for row, col, lab in ((lo, S.C["giant"], "low hot fraction"), (hi, S.C["hot"], "high hot fraction")):
            u = np.asarray(row[f"{band}_pseudo_wavelength"], float)[keep[band]]
            f = np.asarray(row[f"{band}_flux"], float)[keep[band]]
            e = np.asarray(row[f"{band}_flux_error"], float)[keep[band]]
            norm = np.sum(row["bp_flux"]) + np.sum(row["rp_flux"])
            tot[lab] = (u, f / norm)
            a.errorbar(u, 1e3 * f / norm, yerr=1e3 * e / norm, fmt="o-", ms=2, lw=0.6, elinewidth=0.4, color=col,
                       label=f"{lab}: {yr(2455197.5 + row[band + '_obs_time']):.2f}, $f_{{\\rm hot}}$ = {100 * row.f_hot:.0f}%")
        (u1, f1), (u2, f2) = tot.values()
        r.plot(u1, f2 / f1, "o-", ms=2, lw=0.6, color="k")
        r.axhline(1, color="0.6", lw=0.5)
        a.set_title({"bp": "BP (blue photometer)", "rp": "RP (red photometer)"}[band], fontsize=7.5)
        r.set_xlabel("pseudo-wavelength (sample position on the CCD)")
        if j == 0:
            a.set_ylabel("flux per sample\n[$10^{-3}$ of total, e$^-$ s$^{-1}$]")
            r.set_ylabel("high / low")
            a.legend(loc="upper left", fontsize=5.8)
        uu = np.asarray(lo[f"{band}_pseudo_wavelength"], float)[keep[band]]
        lam = u2lam(band, uu)
        o = np.argsort(uu)
        sec = a.secondary_xaxis("top", functions=(lambda x, uu=uu[o], ll=lam[o]: np.interp(x, uu, ll),
                                                  lambda x, uu=uu[o], ll=lam[o]: np.interp(x, ll[np.argsort(ll)], uu[np.argsort(ll)])))
        sec.set_xticks({"bp": [350, 400, 450, 500, 550, 600], "rp": [650, 700, 800, 900, 1000]}[band])
        sec.minorticks_off()
        sec.set_xlabel("approx. wavelength [nm]", fontsize=6.5)
        sec.tick_params(labelsize=6)
    save(fig, "fig_xp_raw")
    plt.close(fig)


def fig_chromatic(plt):
    r = pd.read_csv(PAPER / "results/transit_residuals_fixP.csv").dropna(subset=["res", "cf_al"])
    js = json.loads((PAPER / f"results/joint_{TAG}.json").read_text())
    cc = [c[0] for c in js["chrom_coef_bestfit"][:3]]
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.6), gridspec_kw={"wspace": 0.35})
    a = ax[0]
    a.scatter(r.cf_al, r.res, s=5, color="k", lw=0)
    k = np.polyfit(r.cf_al, r.res, 1)
    xx = np.linspace(r.cf_al.min(), r.cf_al.max(), 10)
    a.plot(xx, np.polyval(k, xx), color=S.C["gaia"], lw=1)
    a.set_xlabel("colour factor  $\\partial w/\\partial\\nu_{\\rm eff}$  [mas per $\\mu$m$^{-1}$]")
    a.set_ylabel("residual of fit without chromatic term [mas]")
    a.set_title("(a) residuals track the colour sensitivity ($\\rho = 0.57$)", fontsize=7.5)
    b = ax[1]
    t = np.linspace(2014.8, 2020.1, 200)
    tau = t - 2017.5
    dnu = cc[0] + cc[1] * tau + cc[2] * tau ** 2
    b.plot(t, 1e3 * dnu, color=S.C["gaia"], lw=1.2, label="fitted $\\Delta\\nu_{\\rm eff}(t)$")
    b.set_ylabel("$\\Delta\\nu_{\\rm eff}$ [$10^{-3}\\,\\mu$m$^{-1}$]")
    b.set_xlabel("year")
    b2 = b.twinx()
    ok = np.isfinite(r.C)
    b2.scatter(r.year[ok], r.C[ok], s=5, color="0.45", lw=0, label="per-transit $G_{\\rm BP}-G_{\\rm RP}$")
    b2.invert_yaxis()
    b2.set_ylabel("$G_{\\rm BP}-G_{\\rm RP}$ (bluer up)", color="0.35")
    b.set_title("(b) fitted colour shift vs T CrB's measured colour", fontsize=7.5)
    h1, l1 = b.get_legend_handles_labels()
    h2, l2 = b2.get_legend_handles_labels()
    b.legend(h1 + h2, l1 + l2, loc="lower center", fontsize=6)
    save(fig, "fig_chromatic")
    plt.close(fig)


def fig_ccd(plt):
    """Why the colour error can be measured inside each transit, and why the transit-averaged colour factor is
    mostly a field-of-view label."""
    ea = pd.read_parquet(PAPER / "data/EpochAstrometryGoldenSample.parquet").set_index("transit_id")
    cc = pd.read_csv(PAPER / "results/ccd_chromatic.csv")
    cc["fov"] = ((cc.transit_id.to_numpy(np.int64) >> 15) & 1).astype(bool)
    # stack all transits: each CCD's centroid and colour factor relative to its own transit's weighted means
    dc, dx, ws = [], [], []
    for tid in cc.transit_id.to_numpy(np.int64):
        e = ea.loc[int(tid)]
        u = np.asarray(e.used_by_agis_al, bool)
        x = np.asarray(e.centroid_pos_al, float)[u]
        s = np.asarray(e.centroid_pos_error_al, float)[u]
        c = np.asarray(e.colour_factor_al, float)[u]
        w = 1 / s ** 2
        dc += list(c - np.sum(w * c) / w.sum())
        dx += list(x - np.sum(w * x) / w.sum())
        ws += list(w)
    dc, dx, ws = map(np.asarray, (dc, dx, ws))
    mean_dnu = float(np.sum(dc * dx * ws) / np.sum(dc ** 2 * ws))
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw={"wspace": 0.32})
    a = ax[0]
    a.scatter(dc, 1e3 * dx, s=1.5, color="0.75", lw=0, label="individual CCDs")
    edges = np.arange(-6.5, 6.6, 1.0)
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (dc >= lo) & (dc < hi)
        if sel.sum() < 20:
            continue
        m = np.sum(ws[sel] * dx[sel]) / ws[sel].sum()
        em = np.std(dx[sel]) / np.sqrt(sel.sum())
        a.errorbar(np.mean(dc[sel]), 1e3 * m, yerr=1e3 * em, fmt="s", ms=3.5, color="k", capsize=1.5, elinewidth=0.7,
                   label="binned" if lo == edges[0] or not a.get_legend_handles_labels()[1].count("binned") else None)
    xx = np.linspace(-6.5, 6.5, 10)
    a.plot(xx, 1e3 * mean_dnu * xx, color=S.C["gaia"], lw=1.1,
           label=f"slope = mean $\\Delta\\nu_{{\\rm eff}}$ = {mean_dnu:+.3f} $\\mu$m$^{{-1}}$")
    a.set_xlim(-6.8, 6.8)
    a.set_ylim(-250, 250)
    a.set_xlabel("CCD colour factor minus transit mean [mas per $\\mu$m$^{-1}$]")
    a.set_ylabel("CCD centroid minus transit mean [$\\mu$as]")
    a.set_title("(a) all 202 transits stacked: CCDs with larger colour factor shift more", fontsize=7.5)
    a.legend(loc="upper left", fontsize=6)
    b = ax[1]
    bins = np.linspace(-3.5, 4.0, 31)
    b.hist(cc.cf_wmean[~cc.fov], bins=bins, histtype="stepfilled", alpha=0.5, color=S.C["gaia"], label="preceding FoV")
    b.hist(cc.cf_wmean[cc.fov], bins=bins, histtype="stepfilled", alpha=0.5, color=S.C["tsu"], label="following FoV")
    b.set_xlabel("transit-averaged colour factor [mas per $\\mu$m$^{-1}$]")
    b.set_ylabel("number of transits")
    b.set_title("(b) averaged over a transit, the colour factor mostly labels the FoV", fontsize=7.5)
    b.legend(loc="upper left", fontsize=6)
    save(fig, "fig_ccd")
    plt.close(fig)


def fig_lambda(plt):
    js, tr, m, d = baseline_model()
    c, *_ = m.lin5(d)
    s2 = m.sig ** 2 + m.floor2(d)
    y = m.w - m.X5 @ c                                    # data minus all non-orbital terms
    d0 = dict(d)
    d0["lam"] = 0.0
    d0["alpha"] = 1.0
    tmpl = m.orbit_w(d0)                                  # unit-amplitude orbit, no hot-light scaling
    f = m.fh
    q = np.quantile(f, np.linspace(0, 1, 6))
    rows = []
    for k in range(5):
        s = (f >= q[k]) & (f <= q[k + 1])
        w = 1 / s2[s]
        A = np.sum(w * y[s] * tmpl[s]) / np.sum(w * tmpl[s] ** 2)
        eA = np.sum(w * tmpl[s] ** 2) ** -0.5
        rows.append((f[s].mean(), A, eA, s.sum()))
    rows = np.array(rows)
    dv = pd.read_parquet(PAPER / f"results/derived_{TAG}.parquet")
    summ = json.loads((PAPER / f"results/derived_summary_{TAG}.json").read_text())
    fmean = summ["fhot_mean_astrometric_transits"]
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw={"wspace": 0.3})
    a = ax[0]
    a.errorbar(100 * rows[:, 0], rows[:, 1], yerr=rows[:, 2], fmt="s", ms=4, color="k", capsize=2, elinewidth=0.7,
               label="orbit size, transits binned by $f_{\\rm hot}$")
    ff = np.linspace(0.08, 0.32, 50)
    alpha, lam_med = float(np.median(dv.alpha_mas)), float(np.median(dv.lam))
    lw_lo, lw_mid, lw_hi = (summ[f"lambda_WD_M_RG_{m_}"] for m_ in (0.69, 0.93, 1.12))
    for lam, col, lab in ((0.0, S.C["giant"], "$\\lambda=0$ (hot light at giant)"), (1.0, "0.45", "$\\lambda=1$ (centre of mass)"),
                          (lam_med, "k", f"$\\lambda={lam_med:.2f}$ (posterior median)"),
                          (lw_mid, S.C["hot"], f"$\\lambda={lw_mid:.2f}$ (at the WD)")):
        a.plot(100 * ff, alpha * (1 - lam * ff) / (1 - lam * fmean), color=col, lw=1.0,
               ls="-" if lam == lam_med else "--", label=lab)
    a.set_xlabel("hot-light fraction $f_{\\rm hot}$ [%]")
    a.set_ylabel("photocentre semi-major axis [mas]")
    a.set_title("(a) the response: how the orbit size follows $f_{\\rm hot}$", fontsize=7.5)
    a.legend(fontsize=5.6, loc="lower left")
    b = ax[1]
    rng = np.random.default_rng(1)
    plx = dv.plx_mas - PLX_BIAS_Z
    dA = dv.a_giant_AU - dv.alpha_mas / plx
    lam_size = dA / (fmean * rng.normal(1, 0.10, len(dv)) * dv.a_giant_AU)
    bins = np.linspace(-1.5, 3.0, 61)
    b.hist(dv.lam, bins=bins, density=True, histtype="stepfilled", alpha=0.35, color="k", label="from the response")
    b.hist(lam_size, bins=bins, density=True, histtype="step", lw=1.2, color=S.C["gaia"], label="from the size")
    top = b.get_ylim()[1] * 1.18
    b.set_ylim(0, top)
    for x, lab, col in ((0, "giant", S.C["giant"]), (1, "centre of mass", "0.4")):
        b.axvline(x, color=col, ls="--", lw=0.8)
        b.text(x, top * 0.985, lab, fontsize=6, color=col, va="top", ha="center",
               bbox=dict(facecolor="white", edgecolor="none", pad=0.5))
    b.axvspan(lw_lo, lw_hi, color=S.C["hot"], alpha=0.25, lw=0)
    b.text(0.5 * (lw_lo + lw_hi), top * 0.985, "WD", fontsize=6, color=S.C["hot"], va="top", ha="center",
           bbox=dict(facecolor="white", edgecolor="none", pad=0.5))
    b.set_xlabel("lever arm $\\lambda$ (units of the giant's orbit)")
    b.set_ylabel("posterior density")
    b.set_title("(b) two largely independent measurements of $\\lambda$", fontsize=7.5)
    b.legend(fontsize=6, loc="upper right", bbox_to_anchor=(1.0, 0.85))
    save(fig, "fig_lambda")
    plt.close(fig)


def fig_veiling(plt):
    v = pd.read_csv(PAPER / "results/rvs_veiling.csv")
    js = json.loads((PAPER / "results/rvs_veiling.json").read_text())
    fit = [r for r in js["fits"] if r["tag"] == XP_TAG and r["f_kind"] == "sed_846_870"][0]
    A, beta = fit["A"], fit["beta"]
    fig, a = plt.subplots(figsize=(3.6, 2.7))
    a.errorbar(100 * v.f_rvs_baseline, v.depth_scale, yerr=v.depth_scale_err, fmt="o", ms=2, color="0.55",
               elinewidth=0.4, label="epochs")
    q = np.quantile(v.f_rvs_baseline, np.linspace(0, 1, 7))
    for k in range(6):
        s = (v.f_rvs_baseline >= q[k]) & (v.f_rvs_baseline <= q[k + 1])
        a.errorbar(100 * v.f_rvs_baseline[s].mean(), v.depth_scale[s].mean(), yerr=v.depth_scale[s].std() / np.sqrt(s.sum()),
                   fmt="s", ms=4, color="k", capsize=2, label="binned" if k == 0 else None)
    ff = np.linspace(0, 0.11, 20)
    a.plot(100 * ff, A * (1 - ff), color=S.C["hot"], ls="--", label="pure dilution ($\\beta = 1$)")
    a.plot(100 * ff, A * (1 - beta * ff), color="k", label=f"fit ($\\beta = {beta:.2f}$)")
    a.set_xlabel("predicted hot fraction at 846–870 nm [%]")
    a.set_ylabel("line-depth scale $s_k$")
    a.set_title("RVS absorption lines dilute as predicted", fontsize=7.5)
    a.legend(fontsize=5.8)
    save(fig, "fig_veiling")
    plt.close(fig)


def main():
    S.setup()
    import matplotlib.pyplot as plt
    for f in (fig_abscissa, fig_xp_raw, fig_ccd, fig_lambda, fig_veiling):
        f(plt)


if __name__ == "__main__":
    main()
