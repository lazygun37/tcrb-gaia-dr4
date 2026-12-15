"""Figure: decomposition of T CrB's Gaia DR4 epoch XP spectra into giant + hot components, on a wavelength axis.

Wavelengths use the DR4 dispersion relation shipped with GaiaXPy (basic external model). Fluxes are put on a
physical scale with a per-pixel transfer function T(u) = F_cal(lambda(u)) / n_int(u), where F_cal is GaiaXPy's
external calibration of T CrB's DR4 mean spectrum and n_int its internally calibrated mean sampled at the same
pseudo-wavelengths (gaiaxpy.convert). The same T(u) is applied to every epoch spectrum and template, so the
(linear) decomposition of xp_hotfrac.py is unchanged; T(u) is exact for T CrB's mean SED and approximate for
other SEDs (it does not deconvolve the line-spread function).

Top row: three epochs (low, intermediate, high hot fraction) with giant (red), hot (blue), sum (grey dashed).
Bottom row: residuals. Right column: the hot component's spectrum, data minus the fitted giant, averaged over
the high-state epochs, compared with the A-star templates used in the fit.

    python tcrb_paper/scripts/fig_xp_spectra.py
"""
import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import figstyle as S  # noqa: E402
import xp_hotfrac as X  # noqa: E402

GX = str(Path(__import__("gaiaxpy").__file__).parent / "config/calibrator_config/dr4/basic") + "/"  # GaiaXPy's DR4 calibration files
MODEL = {"bp": "bp_dr4_v461z-q15", "rp": "rp_dr4_v198u-q18"}
BAND_LIM = {"bp": (380, 650), "rp": (645, 1000)}       # plotted ranges (edges have low response)
LINES = {r"H$\beta$": 486.1, r"H$\alpha$": 656.3, "Ca II": 854.2, r"TiO": 710.0}


def u2lam(band, u):
    D = np.load(GX + MODEL[band] + "_dispersion.npz")["data"]
    o = np.argsort(D[1])
    return np.interp(u, D[1][o], D[0][o])


def transfer():
    """T(u) on X.GRID for BP and RP, from T CrB's calibrated and internal mean spectra."""
    d = S.HERE / "data/xpcal"
    cal = pd.read_pickle(d / "tcrb_cal.pkl")
    con = pd.read_pickle(d / "tcrb_con.pkl")
    sam = np.asarray(pickle.load(open(d / "tcrb_con_sampling.pkl", "rb")))
    lam_cal = np.arange(336, 1021, 1.0)
    fcal = np.asarray(cal.flux.iloc[0])
    out = {}
    for band in ("bp", "rp"):
        n_int = np.asarray(con[con.xp == band.upper()].flux.iloc[0])
        u = X.GRID[band]
        lam = u2lam(band, u)
        out[band] = (lam, np.interp(lam, lam_cal, fcal) / np.interp(u, sam, n_int))
    return out


def main():
    summ = json.loads((S.HERE / "results/xp_hotfrac_baseline.json").read_text())
    res = pd.read_csv(S.HERE / "results/xp_hotfrac_baseline.csv")
    D = S.HERE / "data"
    xp_t = pd.read_parquet(D / "templates/xp_epoch.parquet")
    xp_c = pd.read_parquet(D / "XpEpochSpectrumGoldenSample.parquet")
    ph = pd.read_parquet(D / "templates/epoch_photometry.parquet")
    giants = [int(s) for s in summ["giants"]]
    mix = np.array([summ["giant_mix"][str(s)] for s in giants])
    reg = pd.concat([X.regrid(xp_t[xp_t.source_id == s], X.gflux_map(ph, s)) for s in giants + X.HOT], ignore_index=True)
    tpl = {s: X.template(reg, s)[0] for s in giants + X.HOT}
    Gt = np.column_stack([tpl[s] for s in giants]) @ mix
    Th = np.column_stack([tpl[s] for s in X.HOT])
    tc = X.regrid(xp_c, X.gflux_map(ph, X.TCRB)).merge(res[["transit_id", "f_hot"]], on="transit_id")
    nb = len(X.GRID["bp"])
    T = transfer()
    lam = np.r_[T["bp"][0], T["rp"][0]]
    tf = np.r_[T["bp"][1], T["rp"][1]]
    band = np.r_[np.zeros(nb, bool), np.ones(len(X.GRID["rp"]), bool)]
    show = np.where(band, (lam > BAND_LIM["rp"][0]) & (lam < BAND_LIM["rp"][1]),
                    (lam > BAND_LIM["bp"][0]) & (lam < BAND_LIM["bp"][1]))
    unit = 1e-15

    def decompose(r):
        sig = np.sqrt(r.e ** 2 + (summ["floor"] * np.abs(r.y)) ** 2)
        c, _ = X.fit(r.y, sig, np.column_stack([Gt, Th]))
        g = r.gflux * tf / unit
        return r.y * g, c[0] * Gt * g, (Th @ c[1:]) * g

    # epochs: lowest, median and highest hot fraction among epochs with a typical closure
    tcs = tc.sort_values("f_hot").reset_index(drop=True)
    picks = [tcs.index[int(0.04 * len(tcs))], tcs.index[len(tcs) // 2], tcs.index[int(0.96 * len(tcs))]]

    S.setup()
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(S.PAGE, 4.0))
    gs = fig.add_gridspec(2, 4, height_ratios=[2.6, 1.0], hspace=0.06, wspace=0.08, width_ratios=[1, 1, 1, 1.25])
    for col, k in enumerate(picks):
        r = tcs.loc[k]
        data, gi, ho = decompose(r)
        ax = fig.add_subplot(gs[0, col])
        axr = fig.add_subplot(gs[1, col], sharex=ax)
        for bmask, ls in ((~band, "-"), (band, "-")):
            m = bmask & show
            ax.plot(lam[m], data[m], ls, color="k", lw=1.0, label="T CrB" if bmask is band else None)
            ax.plot(lam[m], gi[m], ls, color=S.C["giant"], lw=0.8, label="giant" if bmask is band else None)
            ax.plot(lam[m], ho[m], ls, color=S.C["hot"], lw=0.8, label="hot (A stars)" if bmask is band else None)
            ax.plot(lam[m], (gi + ho)[m], "--", color="0.45", lw=0.7, label="sum" if bmask is band else None)
            axr.plot(lam[m], 100 * (data - gi - ho)[m] / data[m], ls, color="k", lw=0.8)
        ax.axvspan(BAND_LIM["rp"][0], BAND_LIM["bp"][1], color="0.92", zorder=0)
        yr = 2000 + (r.jd - 2451544.5) / 365.25
        ax.set_title(f"{yr:.2f}: $f_{{\\rm hot}}={100 * r.f_hot:.0f}$%", fontsize=7.5)
        ax.set_ylim(0, None)
        axr.axhline(0, color="0.5", lw=0.5)
        axr.set_ylim(-25, 60)
        axr.set_xlabel(r"$\lambda$ [nm]")
        plt.setp(ax.get_xticklabels(), visible=False)
        if col == 0:
            ax.set_ylabel(r"$F_\lambda$ [$10^{-15}$ W m$^{-2}$ nm$^{-1}$]")
            axr.set_ylabel("resid. [%]")
            ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.98), fontsize=5.8, handlelength=1.5)
            ax.text(0.03, 0.62, "BP", transform=ax.transAxes, fontsize=6.5, color="0.4")
            ax.text(0.75, 0.62, "RP", transform=ax.transAxes, fontsize=6.5, color="0.4")
        else:
            plt.setp(ax.get_yticklabels(), visible=False)
            plt.setp(axr.get_yticklabels(), visible=False)
        for name, wl in LINES.items():
            if name.startswith("H"):
                axr.axvline(wl, color=S.C["hot"], lw=0.4, ls=":")
    # shared y range for the epoch panels
    axes = fig.axes
    ymax = max(a.get_ylim()[1] for a in axes[0:6:2])
    for a in axes[0:6:2]:
        a.set_ylim(0, ymax)

    # right column: mean hot-component spectrum (data - giant) over the high-state epochs
    hi = tc[tc.f_hot > tc.f_hot.quantile(0.6)]
    hs, hm = [], []
    for _, r in hi.iterrows():
        data, gi, ho = decompose(r)
        hs.append(data - gi)
        hm.append(ho)
    hs, hm = np.median(hs, 0), np.median(hm, 0)
    sub = gs[:, 3].subgridspec(1, 2, width_ratios=[0.12, 1])
    ax = fig.add_subplot(sub[1])
    for bmask in (~band, band):
        m = bmask & show
        ax.plot(lam[m], hs[m], "-", color=S.C["hot"], lw=1.1, label="T CrB $-$ giant" if bmask is band else None)
        ax.plot(lam[m], hm[m], "--", color="0.35", lw=0.8, label="A-star templates (fit)" if bmask is band else None)
    ax.axvspan(BAND_LIM["rp"][0], BAND_LIM["bp"][1], color="0.92", zorder=0)
    for name, wl in LINES.items():
        if name.startswith("H"):
            ax.axvline(wl, color=S.C["hot"], lw=0.4, ls=":")
            ax.text(wl + 5, 0.97, name, transform=ax.get_xaxis_transform(), fontsize=6, va="top", color=S.C["hot"])
    ax.yaxis.tick_right()
    ax.yaxis.set_label_position("right")
    ax.set_ylabel(r"$F_\lambda$ [$10^{-15}$ W m$^{-2}$ nm$^{-1}$]")
    ax.set_xlabel(r"$\lambda$ [nm]")
    ax.set_title(f"hot component ({len(hi)} high-state epochs)", fontsize=7.5)
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.9), fontsize=5.8)
    ax.set_ylim(bottom=min(0, 1.1 * np.nanmin(hs[show])))
    S.save(fig, "xp_decomposition")


if __name__ == "__main__":
    main()
