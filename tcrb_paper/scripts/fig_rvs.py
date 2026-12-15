"""Figure: Gaia DR4 RVS spectra of T CrB: the rest-frame mean of the epoch spectra, and trailed spectrograms.

The epoch spectra (RvsEpochSpectrumGoldenSample, 846-870 nm, 0.025 nm pixels, pseudo-continuum normalised) are
in the barycentric observed frame (their cross-correlation shifts follow the epoch RVs with slope 0.99). Top:
mean of the epoch spectra shifted to the rest frame with their own RVs, and the DR4 mean RVS spectrum.
Bottom: trails around the Ca II triplet lines against orbital phase (0 = giant in front, shown twice), binned in
phase (empty bins shaded), flanked by the line track predicted by the Gaia RV orbit (offset by +-0.35 nm so as
not to hide the line).

    python tcrb_paper/scripts/fig_rvs.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import figstyle as S  # noqa: E402

C_KMS = 2.99792458e5
P, T_MAXV = 227.5494, 2455427.51
T_CONJ = 2455029.0 - P / 2     # giant in front: Hinkle+25 T_conj is the conjunction with the giant behind (fig_rv.py)
CA = (850.035, 854.444, 866.452)       # Ca II triplet, vacuum wavelengths [nm] (RVS spectra are in vacuum)
LAM = np.linspace(846.0, 870.0, 961)
NBIN = 25


def main():
    js = json.loads((S.HERE / "results/joint_xpfix_badrift5_fdxp_q.json").read_text())
    K, gam = js["best_fit"]["K"], js["best_fit"]["gamma0"]
    s = pd.read_parquet(S.HERE / "data/RvsEpochSpectrumGoldenSample.parquet")
    r = pd.read_parquet(S.HERE / "data/RvsEpochParametersSingle.parquet")
    m = s.merge(r[["transit_id", "radial_velocity", "rv_validity_flag"]], on="transit_id", how="left")
    m = m[m.rv_validity_flag.fillna(False) & ~m.is_contaminated].reset_index(drop=True)
    F = np.stack(m.flux.values).astype(float)
    jd = 2455197.5 + m.obs_time_rv.values
    phase = ((jd - T_CONJ) / P) % 1.0
    rv = m.radial_velocity.values.astype(float)

    # rest-frame mean
    rest = np.array([np.interp(LAM, LAM / (1 + v / C_KMS), f, left=np.nan, right=np.nan) for f, v in zip(F, rv)])
    mean_rest = np.nanmean(rest, 0)
    mm = pd.read_parquet(S.HERE / "data/catalogue_scan/Spectroscopy__RvsMeanSpectrum.parquet")
    fm = np.asarray(mm.flux.iloc[0], float)
    lam_m = np.linspace(846.0, 870.0, len(fm))

    # phase-binned trail (observed frame)
    edges = np.linspace(0, 1, NBIN + 1)
    trail = np.full((NBIN, len(LAM)), np.nan)
    nper = np.zeros(NBIN, int)
    for b in range(NBIN):
        sel = (phase >= edges[b]) & (phase < edges[b + 1])
        nper[b] = sel.sum()
        if sel.any():
            trail[b] = np.nanmean(F[sel], 0)
    print(f"{len(F)} epochs; phase bins filled {np.sum(nper > 0)}/{NBIN}")

    S.setup()
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(S.PAGE, 5.4))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.9], hspace=0.36, wspace=0.08)
    ax = fig.add_subplot(gs[0, :])
    ax.plot(lam_m, fm, "-", color="0.6", lw=0.8, label="DR4 mean RVS spectrum")
    ax.plot(LAM, mean_rest, "-", color="k", lw=0.6, label=f"mean of {len(F)} epoch spectra (rest frame)")
    for lc in CA:                                    # label each Ca II line just below its core
        near = np.abs(LAM - lc) < 0.3
        ax.text(lc, np.nanmin(mean_rest[near]) - 0.04, "Ca II", color=S.C["hot"], fontsize=6.5, ha="center", va="top")
    ax.set_xlim(846, 870)
    ax.set_ylim(0.2, 1.15)
    ax.set_xlabel(r"$\lambda$ [nm]")
    ax.set_ylabel("normalised flux")
    ax.legend(loc="lower center", bbox_to_anchor=(0.635, 0.02), fontsize=6.5)
    ax.text(0.005, 0.06, "(a)", transform=ax.transAxes, va="bottom", fontsize=7.5)

    pp = np.linspace(0, 2, 400)
    vmod = gam + K * np.cos(2 * np.pi * (T_CONJ + pp * P - T_MAXV) / P)
    for k, lc in enumerate(CA):
        a = fig.add_subplot(gs[1, k])
        w = 0.9
        sel = (LAM > lc - w) & (LAM < lc + w)
        img = np.vstack([trail[:, sel], trail[:, sel]])
        lo, hi = np.nanpercentile(img, [2, 99])
        cmap = plt.get_cmap("Greys_r").copy()
        cmap.set_bad("#d9cfc1")
        a.imshow(np.ma.masked_invalid(img), origin="lower", aspect="auto", cmap=cmap, vmin=lo, vmax=hi,
                 extent=[LAM[sel][0], LAM[sel][-1], 0, 2], interpolation="nearest")
        a.plot(lc * (1 + vmod / C_KMS) + 0.35, pp, "-", color=S.C["gaia"], lw=0.7, alpha=0.9)
        a.plot(lc * (1 + vmod / C_KMS) - 0.35, pp, "-", color=S.C["gaia"], lw=0.7, alpha=0.9)
        a.axvline(lc * (1 + gam / C_KMS), color="w", lw=0.4, ls=":")
        a.set_xlabel(r"$\lambda$ [nm]")
        a.set_title(f"Ca II {lc:.1f}", fontsize=7.5)
        if k == 0:
            a.set_ylabel("orbital phase")
            a.text(0.03, 0.03, "(b)", transform=a.transAxes, va="bottom", fontsize=7.5, color="k",
                   bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.85))
        else:
            plt.setp(a.get_yticklabels(), visible=False)
    S.save(fig, "rvs_spectra")


if __name__ == "__main__":
    main()
