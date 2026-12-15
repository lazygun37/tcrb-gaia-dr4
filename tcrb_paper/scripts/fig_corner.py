"""Figure: posterior of the baseline joint fit (emcee), with the DR4 catalogue parallax for comparison.

The five astrometric parameters are marginalised analytically in the fit; the parallax shown is drawn from its
conditional posterior for each sample (joint_fit.derived), so its marginal is the full posterior. The DR4
single-star catalogue parallax (1.1182 +- 0.0193 mas before correction) is shown as a band in every panel involving the parallax.
Both parallaxes are corrected for the DR4 tentative parallax bias Z (Lindegren et al. 2026), which is the
same for both since it depends only on magnitude, colour and position.

    python tcrb_paper/scripts/fig_corner.py [--tag xpfix_badrift5_fdxp_q]
"""
import argparse
import sys
from pathlib import Path

import corner
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import figstyle as S  # noqa: E402
from derived import PLX_BIAS_Z  # noqa: E402

PLX_DR4, PLX_DR4_ERR = 1.1182 - PLX_BIAS_Z, 0.0193
COLS = [("alpha_mas", r"$\alpha$ [mas]"), ("lam", r"$\lambda$"), ("i_deg", r"$i$ [$^\circ$]"), ("Omega_deg", r"$\Omega$ [$^\circ$]"),
        ("omega_deg", r"$\omega$ [$^\circ$]"), ("K_kms", r"$K_\mathrm{RG}$ [km s$^{-1}$]"), ("gamma_gaia", r"$\gamma$ [km s$^{-1}$]"),
        ("plx_mas", r"$\varpi$ [mas]"), ("s_ast_mas", r"$s_{\rm P}$ [mas]"), ("s_ast1_mas", r"$s_{\rm F}$ [mas]"),
        ("s_rv_kms", r"$s_{\rm RV}$ [km s$^{-1}$]")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="xpfix_badrift5_fdxp_q")
    a = ap.parse_args()
    d = pd.read_parquet(S.HERE / f"results/derived_{a.tag}.parquet")
    d["plx_mas"] = d.plx_mas - PLX_BIAS_Z
    cols = [(c, l) for c, l in COLS if c in d]
    X = np.column_stack([d[c].values for c, _ in cols])
    S.setup()
    import matplotlib.pyplot as plt
    plt.rcParams.update({"xtick.top": False, "ytick.right": False, "xtick.minor.visible": False,
                         "ytick.minor.visible": False})
    n = len(cols)
    fig = plt.figure(figsize=(S.PAGE, S.PAGE))
    jp = [c for c, _ in cols].index("plx_mas")
    rng = [(np.percentile(X[:, k], 0.2), np.percentile(X[:, k], 99.8)) for k in range(n)]
    lo, hi = rng[jp]
    rng[jp] = (min(lo, PLX_DR4 - 2.2 * PLX_DR4_ERR), max(hi, PLX_DR4 + 2.2 * PLX_DR4_ERR))
    corner.corner(X, labels=[l for _, l in cols], fig=fig, range=rng, bins=30, smooth=1.0,
                  quantiles=[0.16, 0.5, 0.84], show_titles=False, max_n_ticks=3,
                  label_kwargs={"fontsize": 7.5}, labelpad=0.12,
                  hist_kwargs={"lw": 0.8}, plot_datapoints=False, fill_contours=True,
                  levels=(0.393, 0.865), color="#2B4C7E")
    axes = np.array(fig.axes).reshape(n, n)
    band = dict(color=S.C["gaia"], alpha=0.25, lw=0, zorder=0)
    for k in range(n):
        if k == jp:
            axes[jp, jp].axvspan(PLX_DR4 - PLX_DR4_ERR, PLX_DR4 + PLX_DR4_ERR, **band)
            axes[jp, jp].axvline(PLX_DR4, color=S.C["gaia"], lw=0.8)
        elif k > jp:      # parallax on the x axis
            axes[k, jp].axvspan(PLX_DR4 - PLX_DR4_ERR, PLX_DR4 + PLX_DR4_ERR, **band)
        else:             # parallax on the y axis
            axes[jp, k].axhspan(PLX_DR4 - PLX_DR4_ERR, PLX_DR4 + PLX_DR4_ERR, **band)
    for ax in axes.ravel():
        ax.tick_params(labelsize=5.5, length=2)
    # compact titles: median +err -err with a precision set by the error
    for k in range(n):
        q = np.percentile(X[:, k], [16, 50, 84])
        err = min(q[2] - q[1], q[1] - q[0])
        dec = max(0, int(-np.floor(np.log10(err))) + 1)
        axes[k, k].set_title(f"${q[1]:.{dec}f}^{{+{q[2]-q[1]:.{dec}f}}}_{{-{q[1]-q[0]:.{dec}f}}}$", fontsize=6.5, pad=2)
    axes[0, n - 1].plot([], [], color=S.C["gaia"], lw=4, alpha=0.4, label="DR4 catalogue parallax\n(single-star solution)")
    axes[0, n - 1].legend(loc="upper right", fontsize=7, frameon=False)
    q = np.percentile(d.plx_mas, [16, 50, 84])
    print(f"orbit-fit parallax {q[1]:.4f} +{q[2]-q[1]:.4f} -{q[1]-q[0]:.4f}; DR4 catalogue {PLX_DR4} +- {PLX_DR4_ERR}; "
          f"difference {PLX_DR4 - q[1]:.3f} +- {np.hypot(PLX_DR4_ERR, (q[2]-q[0])/2):.3f} mas")
    S.save(fig, "corner")


if __name__ == "__main__":
    main()
