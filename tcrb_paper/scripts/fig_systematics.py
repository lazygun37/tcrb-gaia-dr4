"""Figure: the two astrometric systematics of T CrB (post-freeze baseline, BA4).

(a) Chromatic error Delta nu_eff = nu_used - nu_true measured within each transit (slope of the CCD centroids
    against colour_factor_al; ccd_chromatic.py), in half-year means, against the prediction from the epoch XP
    spectra on Gaia's scale (no free parameters).
(b) Along-scan residuals of each field of view (data minus orbit, astrometric parameters and the XP chromatic shift),
    binned, with the fitted field-of-view terms: constant offsets plus a 4th-order drift of their difference.

    PYTHONPATH=. python tcrb_paper/scripts/fig_systematics.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import figstyle as S  # noqa: E402
import joint_fit as J  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
TAG = "xpfix_badrift5_fdxp_q"
yr = lambda jd: 2000 + (jd - 2451544.5) / 365.25  # noqa: E731


def wmean(x, e):
    w = 1 / e ** 2
    return np.sum(w * x) / w.sum(), 1 / np.sqrt(w.sum())


def main():
    S.setup()                                    # the paper's shared figure style
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(S.COL, 4.6), sharex=True, gridspec_kw={"hspace": 0.08})

    # (a) chromatic error
    d = pd.read_csv(HERE / "results/ccd_chromatic.csv")
    xp = pd.read_csv(HERE / "results/nu_eff_xp_bb_E0.10.csv").sort_values("jd")
    d["e"] = d.dnu_err * np.sqrt(json.loads((HERE / "results/ccd_chromatic.json").read_text())["median_chi2r_within"])
    d["y"] = yr(d.jd)
    d["pred"] = J.NU_USED - (np.interp(d.jd, xp.jd, xp.nu_xp) - 0.030)
    ax[0].plot(yr(xp.jd), 1e3 * (J.NU_USED - (xp.nu_xp - 0.030)), ".", color=S.C["hot"], ms=1.6, alpha=0.35, zorder=1)
    edges = np.arange(2014.75, 2020.26, 0.5)
    idx = np.digitize(d.y, edges)
    first = True
    for k in np.unique(idx):
        g = d[idx == k]
        if len(g) < 4:
            continue
        w = 1 / g.e ** 2
        m, e = wmean(g.dnu.values, g.e.values)
        x0 = np.average(g.y, weights=w)
        ax[0].errorbar(x0, 1e3 * m, 1e3 * e, fmt="o", color="k", ms=3, capsize=0, zorder=3, elinewidth=0.7,
                       label="measured within transits" if first else None)
        ax[0].plot(x0 + 0.04, 1e3 * np.average(g.pred, weights=w), "s", mfc="none", mec=S.C["hot"], ms=4.5, mew=0.9, zorder=2,
                   label="predicted from the epoch XP spectra" if first else None)
        first = False
    ax[0].axhline(0, color="0.6", lw=0.5)
    ax[0].set_ylabel(r"$\Delta\nu_{\rm eff}$ [$10^{-3}\,\mu$m$^{-1}$]")
    ax[0].set_ylim(-20, 95)
    ax[0].legend(loc="upper right")
    ax[0].text(0.03, 0.94, "(a)", transform=ax[0].transAxes, va="top")

    # (b) field-of-view terms
    js = json.loads((HERE / f"results/joint_{TAG}.json").read_text())
    tr, rvd, _ = J.load(None)
    m = J.model_from_json(js, tr, rvd)
    p = m.unpack([js["best_fit"][k] for k in m.names])
    c, *_ = m.lin5(p)
    res = m.w - m.orbit_w(p) - m.X5[:, :5] @ c[:5]
    sysm = m.X5[:, 5:] @ c[5:]
    s = np.sqrt(m.sig ** 2 + m.floor2(p))
    y = yr(m.t)
    o = np.argsort(m.t)
    tt = np.linspace(m.t.min(), m.t.max(), 400)
    tau = (tt - J.T_ASTROM) / 365.25
    dlt = sum(c[6 + k] * tau ** k for k in range(1, js["ba_drift"] + 1))
    for fv, col, lab, sgn, off in ((False, S.C["gaia"], "preceding FoV", +1, c[5]), (True, S.C["hermes"], "following FoV", -1, c[6])):
        sel = m.fov == fv
        bi = np.digitize(y[sel], np.arange(2014.75, 2020.26, 0.25))
        for k in np.unique(bi):
            g = bi == k
            mm, ee = wmean(res[sel][g], s[sel][g])
            sparse = g.sum() < 3                       # bins with 1-2 transits: shown as open symbols (revision)
            ax[1].errorbar(np.mean(y[sel][g]), 1e3 * mm, 1e3 * ee, fmt="o", color=col, ms=2.5, capsize=0, elinewidth=0.7,
                           mfc="white" if sparse else col, alpha=0.7 if sparse else 1.0)
        ax[1].plot(yr(tt), 1e3 * (off + sgn * dlt), color=col, lw=1.0, label=lab)
    ax[1].axhline(0, color="0.6", lw=0.5)
    ax[1].set_ylabel(r"along-scan residual [$\mu$as]")
    ax[1].set_xlabel("year")
    ax[1].legend(loc="upper center", ncol=2)
    ax[1].text(0.03, 0.94, "(b)", transform=ax[1].transAxes, va="top")
    lo, hi = np.percentile(1e3 * sysm, [0, 100])
    ax[1].set_ylim(min(-250, lo - 50), max(250, hi + 50))
    ax[1].set_xlim(2014.85, 2020.2)
    S.save(fig, "systematics")


if __name__ == "__main__":
    main()
