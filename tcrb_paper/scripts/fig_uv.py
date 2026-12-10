"""Figure: HST/STIS UV spectra of T CrB and the reddening from the 2175 A bump.

(a) Visit 02 (2022-03-11) E140M+E230M and visit 52 (2022-09-09) E230M, binned, with the main emission lines
    marked, the continuum points used in the fit, and the best-fit reddened power law for visit 02 (drawn over
    its fitted range only).
(b), (c) Continuum points divided by the fitted *intrinsic* (unreddened) power law, i.e. the transmission
    10^(-0.4 E(B-V) k(lambda)) seen by each visit, against CCM89 curves for E(B-V) = 0, 0.10 +- 0.02 and 0.15.
(d) E(B-V) from all fit variants with acceptable chi2 (uv_reddening.py), and the adopted 0.10 +- 0.02.

    python tcrb_paper/scripts/fig_uv.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).parent))
import figstyle as S  # noqa: E402
import uv_reddening as U  # noqa: E402

E_ADOPT, E_ERR = 0.10, 0.02
LINE_IDS = {"Si IV": 1397, "C IV": 1549, "He II": 1640, "N III]": 1750, "Al III": 1858, "C III]": 1908,
            "C II]": 2326, "Fe II": 2620, "Mg II": 2800}
VCOL = {"visit02": "#222222", "visit52": "#0072B2"}
VLAB = {"visit02": "2022 Mar 11 (visit 02; STIS E140M + E230M)", "visit52": "2022 Sep 9 (visit 52; STIS E230M)"}
FITRANGE = {"visit02": (1700, 2900), "visit52": (1612, 3100)}


def binned(w, f, width=4.0):
    edges = np.arange(w.min(), w.max() + width, width)
    i = np.digitize(w, edges)
    wb = np.array([w[i == k].mean() for k in np.unique(i)])
    fb = np.array([np.median(f[i == k]) for k in np.unique(i)])
    return wb, fb


def intrinsic_fit(x, y, e):
    E, sE, chi, p = U.fit(x, y, e, "powerlaw")
    lnC0, beta = p[1], p[2]
    C = lambda lam: np.exp(lnC0 + beta * np.log(lam / 2200.0))  # noqa: E731
    return E, sE, C


def main():
    S.setup()
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(S.PAGE, 5.2))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1.0], hspace=0.32, wspace=0.28)
    ax = fig.add_subplot(gs[0, :])
    fits = {}
    for v in ("visit02", "visit52"):
        w, f, e = U.load(v)
        wb, fb = binned(w, f)
        ax.plot(wb, fb * 1e13, "-", color=VCOL[v], lw=0.5, alpha=0.85 if v == "visit02" else 0.6, label=VLAB[v])
        lo, hi = FITRANGE[v]
        x, y, er = U.continuum(w, f, 20, "median", lo, hi)
        E, sE, C = intrinsic_fit(x, y, er)
        fits[v] = (x, y, er, E, sE, C)
        ax.errorbar(x, y * 1e13, yerr=er * 1e13, fmt="o", ms=2.2, mfc=VCOL[v], mec="w", mew=0.3, ecolor=VCOL[v],
                    elinewidth=0.4, zorder=5)
    x, y, er, E, sE, C = fits["visit02"]
    xx = np.linspace(*FITRANGE["visit02"], 600)
    ax.plot(xx, C(xx) * 10 ** (-0.4 * E * U.ccm(xx)) * 1e13, "-", color=S.C["gaia"], lw=1.1, zorder=6,
            label=f"reddened power law, {FITRANGE['visit02'][0]}–{FITRANGE['visit02'][1]} Å ($E(B-V)={E:.3f}$)")
    ax.plot([], [], "o", ms=2.5, color="0.3", label="continuum points (lines masked)")
    for name, wl in LINE_IDS.items():              # labels in the empty band below the spectrum
        ax.text(wl, 0.35, name, fontsize=6.2, ha="center", va="bottom", rotation=90, color="0.15")
        ax.plot([wl, wl], [1.75, 2.05], "-", color="0.45", lw=0.5)
    ax.set_xlim(1150, 3120)
    ax.set_ylim(0, 9.5)
    ax.set_xlabel("wavelength [Å]")
    ax.set_ylabel(r"$F_\lambda$ [$10^{-13}$ erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$]")
    ax.legend(loc="upper left", bbox_to_anchor=(0.40, 0.995), fontsize=6.2)
    ax.text(0.006, 0.97, "(a)", transform=ax.transAxes, va="top", fontsize=7.5)

    for col, v in enumerate(("visit02", "visit52")):
        a = fig.add_subplot(gs[1, col])
        x, y, er, E, sE, C = fits[v]
        xx = np.linspace(1600, 3100, 400)
        band_lo = 10 ** (-0.4 * (E_ADOPT + E_ERR) * U.ccm(xx))
        band_hi = 10 ** (-0.4 * (E_ADOPT - E_ERR) * U.ccm(xx))
        # each curve normalised at 2700 A, where extinction differences are small, to compare shapes
        n = lambda t: t / np.interp(2700, xx, t)  # noqa: E731
        a.fill_between(xx, n(band_lo), n(band_hi), color=S.C["gaia"], alpha=0.25, lw=0, label=f"$E(B-V)={E_ADOPT:.2f}\\pm{E_ERR:.2f}$")
        a.plot(xx, n(10 ** (-0.4 * 0.0 * U.ccm(xx))), "--", color="0.4", lw=0.8, label="$E(B-V)=0$")
        a.plot(xx, n(10 ** (-0.4 * 0.15 * U.ccm(xx))), ":", color="#009E73", lw=1.0, label="$E(B-V)=0.15$")
        tr = y / C(x) / 10 ** (0.4 * 0)                       # observed / intrinsic power law
        trn = tr / np.interp(2700, x, 10 ** (-0.4 * E * U.ccm(x)))
        a.errorbar(x, trn, yerr=er / C(x) / np.interp(2700, x, 10 ** (-0.4 * E * U.ccm(x))), fmt="o", ms=2.2,
                   color=VCOL[v], elinewidth=0.4)
        a.set_xlim(1600, 3100)
        a.set_ylim(0.55, 1.35)
        a.set_xlabel("wavelength [Å]")
        if col == 0:
            a.set_ylabel("observed / intrinsic")
        a.set_title(f"({'bc'[col]}) {VLAB[v].split(' (')[0]}: $E(B-V)={E:.3f}\\pm{sE:.3f}$", fontsize=7)
        if col == 1:
            a.legend(loc="upper left", fontsize=5.8)

    a = fig.add_subplot(gs[1, 2])
    t = pd.read_csv(S.HERE / "results/uv_reddening_variants.csv")
    t = t.drop_duplicates(subset=["visit", "model", "bin", "env", "E"])
    good = t[t.chi2nu < 3.5].reset_index(drop=True)
    ypos = np.arange(len(good))
    for k, r in good.iterrows():
        a.errorbar(r.E, k, xerr=r.sE, fmt="o" if r.model == "powerlaw" else "s", ms=2.5, color=VCOL[r.visit],
                   elinewidth=0.5)
    a.axvspan(E_ADOPT - E_ERR, E_ADOPT + E_ERR, color=S.C["gaia"], alpha=0.25, lw=0)
    a.axvline(E_ADOPT, color=S.C["gaia"], lw=0.8)
    a.axvline(0.15, color="#009E73", lw=0.8, ls=":")
    a.text(0.151, len(good) - 0.5, "IUE (1982)", fontsize=5.5, color="#009E73", va="top", rotation=90)
    a.set_yticks([])
    a.set_xlim(0.0, 0.18)
    a.set_xlabel("$E(B-V)$")
    a.set_title("(d) fit variants ($\\chi^2_\\nu<3.5$)", fontsize=7)
    a.plot([], [], "o", color="0.3", ms=2.5, label="power law")
    a.plot([], [], "s", color="0.3", ms=2.5, label="curved")
    a.legend(loc="lower left", fontsize=5.6)
    S.save(fig, "uv_reddening")


if __name__ == "__main__":
    main()
