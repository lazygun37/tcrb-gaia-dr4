"""Figure: forward-modelled decomposition of T CrB's Gaia DR4 epoch XP spectra (giant + hot continuum + nebular + lines).

Baseline (default --tag bb_E0.10, xp_physfit.py --disc-mode bb): giant from the nearby-giant family at the fitted
colour, a blackbody hot continuum (T_hot_best), nebular continuum and lines. The older description below applies
to the superseded disc fits.

Uses the baseline forward-model fit at fixed E(B-V) (xp_fwdfit.py --hot-model disc --mix fixed --fix-E 0.08,
results/xp_hotfrac_<tag>.json): giant = empirical template mixture reddened to E(B-V); hot = steady-state disc
(outer-edge T_out), hydrogen nebular continuum and emission-line groups, all forward-modelled through the DR4 XP
instrument model. Fluxes are put on a physical scale with the transfer function of fig_xp_spectra.transfer().

Left three columns: epochs with low, median and high hot fraction, components and residuals. Right: the observed
hot spectrum (T CrB minus fitted giant) averaged over high-state epochs, with the summed hot model and its parts.

    PYTHONPATH=. python tcrb_paper/scripts/fig_xp_fwd.py [--tag disc_fixed_E0.08]
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

sys.path.insert(0, str(Path(__file__).parent))
import figstyle as S  # noqa: E402
import xp_hotfrac as X  # noqa: E402
import xpfwd as F  # noqa: E402
from fig_xp_spectra import BAND_LIM, transfer  # noqa: E402
from xp_fwdfit import HOT_LINES, KLAM, KLAMG, LAMG, kappa  # noqa: E402

COMP = {"giant": ("giant", S.C["giant"], "-"), "continuum": ("hot continuum", S.C["hot"], "-"),
        "nebular": ("nebular cont.", "#009E73", "-"), "lines": ("em. lines", "#CC79A7", "-")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="bb_E0.10")
    a = ap.parse_args()
    js = json.loads((S.HERE / f"results/xp_hotfrac_{a.tag}.json").read_text())
    res = pd.read_csv(S.HERE / f"results/xp_hotfrac_{a.tag}.csv")
    E, Tout, tstar = js["E_BV_best"], js["T_hot_best"], js.get("t_star", 6e5)
    D = S.HERE / "data"
    xp_c = pd.read_parquet(D / "XpEpochSpectrumGoldenSample.parquet")
    ph = pd.read_parquet(D / "templates/epoch_photometry.parquet")
    kap = kappa()
    red = 10 ** (-0.4 * E * KLAM)
    if "family_c" in js["giant_mix"]:     # giant from the nearby-giant family (giant_family.py), forward-modelled
        fam = np.load(D / "templates/giant_family.npz")
        sed = np.exp(np.array([np.polyval(fam["coef"][:, k], js["giant_mix"]["family_c"]) for k in range(len(F.LAM))]))
        giant = F.on_grid(sed * red, X.GRID) / (kap * F.g_flux(sed * red))
    else:                                 # empirical epoch-XP templates (xp_fwdfit.py)
        xp_t = pd.read_parquet(D / "templates/xp_epoch.parquet")
        apx = pd.read_parquet(D / "cone4deg_apxp.parquet").set_index("source_id")
        giants = [int(s) for s in js["giant_mix"]]
        mix = np.array([js["giant_mix"][str(s)] for s in giants])
        reg = pd.concat([X.regrid(xp_t[xp_t.source_id == s], X.gflux_map(ph, s)) for s in giants], ignore_index=True)
        Gt = np.column_stack([X.template(reg, s)[0] for s in giants])
        Ej = np.array([float(apx.loc[s].azero_gspphot) / 3.1 for s in giants])
        giant = np.column_stack([Gt[:, j] * 10 ** (-0.4 * (E - Ej[j]) * KLAMG) for j in range(len(giants))]) @ mix
    hot_seds = {"continuum": F.planck(Tout) if js.get("disc_mode") == "bb" else F.disc(Tout, tstar), "nebular": F.nebular_h(), **{g: F.line_group(g) for g in HOT_LINES}}
    H = {k: F.on_grid(v * red, X.GRID) / (kap * F.g_flux(v * red)) for k, v in hot_seds.items()}
    names = list(H)
    M = np.column_stack([giant] + [H[k] for k in names])
    tc = X.regrid(xp_c, X.gflux_map(ph, X.TCRB)).merge(res[["transit_id", "f_hot"]], on="transit_id")
    T = transfer()
    tf = np.r_[T["bp"][1], T["rp"][1]]
    lam = LAMG
    nb = len(X.GRID["bp"])
    band = np.r_[np.zeros(nb, bool), np.ones(len(X.GRID["rp"]), bool)]
    show = np.where(band, (lam > BAND_LIM["rp"][0]) & (lam < BAND_LIM["rp"][1]),
                    (lam > BAND_LIM["bp"][0]) & (lam < BAND_LIM["bp"][1]))
    unit = 1e-15

    def decompose(r):
        sig = np.sqrt(r.e ** 2 + (0.02 * np.abs(r.y)) ** 2)
        c, _ = nnls(M / sig[:, None], r.y / sig)
        g = r.gflux * tf / unit
        parts = {"giant": c[0] * M[:, 0] * g}
        cols = {k: c[1 + j] * M[:, 1 + j] * g for j, k in enumerate(names)}
        parts["continuum"] = cols["continuum"]
        parts["nebular"] = cols["nebular"]
        parts["lines"] = sum(cols[k] for k in HOT_LINES)
        return r.y * g, parts

    tcs = tc.sort_values("f_hot").reset_index(drop=True)
    picks = [int(0.04 * len(tcs)), len(tcs) // 2, int(0.96 * len(tcs))]

    S.setup()
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(S.PAGE, 4.1))
    gs = fig.add_gridspec(2, 4, height_ratios=[2.6, 1.0], hspace=0.06, wspace=0.08, width_ratios=[1, 1, 1, 1.25])
    top_axes = []
    for col, k in enumerate(picks):
        r = tcs.loc[k]
        data, parts = decompose(r)
        model = sum(parts.values())
        ax = fig.add_subplot(gs[0, col])
        axr = fig.add_subplot(gs[1, col], sharex=ax)
        top_axes.append(ax)
        for bmask in (~band, band):
            m = bmask & show
            first = bmask is band
            ax.plot(lam[m], data[m], "-", color="k", lw=1.0, label="T CrB" if first else None)
            for key, (lab, colr, ls) in COMP.items():
                ax.plot(lam[m], parts[key][m], ls, color=colr, lw=0.8, label=lab if first else None)
            ax.plot(lam[m], model[m], "--", color="0.45", lw=0.7, label="sum" if first else None)
            axr.plot(lam[m], 100 * (data - model)[m] / data[m], "-", color="k", lw=0.8)
        ax.axvspan(BAND_LIM["rp"][0], BAND_LIM["bp"][1], color="0.92", zorder=0)
        yr = 2000 + (r.jd - 2451544.5) / 365.25
        ax.set_title(f"{yr:.2f}: $f_{{\\rm hot}}={100 * r.f_hot:.0f}$%", fontsize=7.5)
        axr.axhline(0, color="0.5", lw=0.5)
        axr.set_ylim(-20, 30)
        axr.set_xlabel(r"$\lambda$ [nm]")
        for wl in (486.1, 656.3):
            axr.axvline(wl, color=S.C["hot"], lw=0.4, ls=":")
        plt.setp(ax.get_xticklabels(), visible=False)
        if col == 0:
            ax.set_ylabel(r"$F_\lambda$ [$10^{-15}$ W m$^{-2}$ nm$^{-1}$]")
            axr.set_ylabel("resid. [%]")
            ax.legend(loc="upper left", fontsize=5.6, handlelength=1.4)
            ax.text(0.03, 0.42, "BP", transform=ax.transAxes, fontsize=6.5, color="0.4")
            ax.text(0.75, 0.42, "RP", transform=ax.transAxes, fontsize=6.5, color="0.4")
        else:
            plt.setp(ax.get_yticklabels(), visible=False)
            plt.setp(axr.get_yticklabels(), visible=False)
    ymax = max(a.get_ylim()[1] for a in top_axes)
    for a_ in top_axes:
        a_.set_ylim(0, ymax)

    # right: observed hot spectrum (data - giant), high-state median, against the hot model
    hi = tc[tc.f_hot > tc.f_hot.quantile(0.6)]
    obs_hot, mod = [], {k: [] for k in ("continuum", "nebular", "lines")}
    for _, r in hi.iterrows():
        data, parts = decompose(r)
        obs_hot.append(data - parts["giant"])
        for k in mod:
            mod[k].append(parts[k])
    obs_hot = np.median(obs_hot, 0)
    mod = {k: np.median(v, 0) for k, v in mod.items()}
    sub = gs[:, 3].subgridspec(1, 2, width_ratios=[0.12, 1])
    ax = fig.add_subplot(sub[1])
    for bmask in (~band, band):
        m = bmask & show
        first = bmask is band
        ax.plot(lam[m], obs_hot[m], "-", color="k", lw=1.1, label="T CrB $-$ giant" if first else None)
        ax.plot(lam[m], sum(mod.values())[m], "--", color="0.45", lw=0.8, label="hot model" if first else None)
        for key in ("continuum", "nebular", "lines"):
            lab, colr, ls = COMP[key]
            ax.plot(lam[m], mod[key][m], ls, color=colr, lw=0.8, label=lab if first else None)
    ax.axvspan(BAND_LIM["rp"][0], BAND_LIM["bp"][1], color="0.92", zorder=0)
    ax.axhline(0, color="0.6", lw=0.4)
    for name, wl in ((r"H$\beta$", 486.1), (r"H$\alpha$", 656.3)):
        ax.axvline(wl, color=S.C["hot"], lw=0.4, ls=":")
        ax.text(wl + 5, 0.97, name, transform=ax.get_xaxis_transform(), fontsize=6, va="top", color=S.C["hot"])
    ax.yaxis.tick_right()
    ax.yaxis.set_label_position("right")
    ax.set_ylabel(r"$F_\lambda$ [$10^{-15}$ W m$^{-2}$ nm$^{-1}$]")
    ax.set_xlabel(r"$\lambda$ [nm]")
    ax.set_title(f"hot component ({len(hi)} high-state epochs)", fontsize=7.5)
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.92), fontsize=5.6, handlelength=1.0,
              handletextpad=0.4, borderaxespad=0.2)                           # empty region right of H-alpha
    S.save(fig, "xp_decomposition")
    print(f"E(B-V)={E}, T_out={Tout}, epochs shown f_hot = {[round(tcs.loc[k].f_hot, 3) for k in picks]}")


if __name__ == "__main__":
    main()
