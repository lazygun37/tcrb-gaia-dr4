"""Figure: T CrB's astrometric orbit from Gaia DR4 epoch astrometry (baseline joint fit).

Panels: (a) the photocentre orbit (large), with an inset of the full apparent sky motion (proper motion + parallax
+ orbit) and the transits; the photocentre panel
with each transit drawn as its 1-D constraint: a line perpendicular to the scan direction, offset from the model
position by the along-scan residual; plus the giant's orbit (from K, P, i and the parallax) and its angular size;
(b) along-scan orbital displacement against time; (c) O-C. Data are corrected for the fitted chromatic and
field-of-view terms, so (c) shows w - (5 astrometric parameters) - (systematics terms).

    PYTHONPATH=. python tcrb_paper/scripts/fig_orbit.py [--tag fixP_chrom2_fdxp]
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from matplotlib import cm, colors
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle, Ellipse

sys.path.insert(0, str(Path(__file__).parent))
import figstyle as S  # noqa: E402
from derived import PLX_BIAS_Z  # noqa: E402
from joint_fit import AU_KM, T_ASTROM, T_REF, Model, load, model_from_json  # noqa: E402

from dr4triples.dayzero.epochfit import campbell_to_thiele_innes  # noqa: E402

RA, DEC = np.radians(239.8757), np.radians(25.9202)
R_GIANT_AU = 66.0 * 0.00465047          # volume radius from the CHARA H-band diameter (giant_radius.py)


def parallax_factors(jd):
    e = get_body_barycentric("earth", Time(jd, format="jd", scale="tcb"))
    X, Y, Z = (1.01 * v.to("au").value for v in (e.x, e.y, e.z))      # Gaia at L2: ~1% beyond Earth
    return X * np.sin(RA) - Y * np.cos(RA), X * np.cos(RA) * np.sin(DEC) + Y * np.sin(RA) * np.sin(DEC) - Z * np.cos(DEC)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="xpfix_badrift5_fdxp_q")
    a = ap.parse_args()
    js = json.loads((S.HERE / f"results/joint_{a.tag}.json").read_text())
    tr, rvd, sets = load(None)
    m = model_from_json(js, tr, rvd)
    d = m.unpack([js["best_fit"][k] for k in m.names])
    c, cov, *_ = m.lin5(d)
    s_ast = np.sqrt(np.mean(m.floor2(d) * np.ones(len(m.w))))
    P = d["P"]
    i_deg = np.degrees(np.arccos(d["cosi"]))
    A, B, F, G = campbell_to_thiele_innes(d["alpha"], i_deg, d["Omega"], d["omega"])
    psi = tr.psi.values
    sp, cp = np.sin(psi), np.cos(psi)
    orb_al = m.orbit_w(d)
    five = m.X5[:, :5] @ c[:5]
    chrom = m.X5[:, 5:] @ c[5:] if m.X5.shape[1] > 5 else 0.0
    res = m.w - five - chrom - orb_al
    sig = np.sqrt(m.sig ** 2 + m.floor2(d))
    t = tr.jd.values
    year = 2000 + (t - 2451544.5) / 365.25
    norm = colors.Normalize(year.min(), year.max())
    cmap = cm.viridis

    def orb_xy(jd, scale=1.0):
        M = 2 * np.pi * (jd - T_REF) / P
        X, Y = np.cos(M), np.sin(M)
        return scale * (B * X + G * Y), scale * (A * X + F * Y)          # (dRA*, dDec) [mas]

    S.setup()
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(S.PAGE, 7.6))
    outer = fig.add_gridspec(2, 1, height_ratios=[4.6, 2.0], hspace=0.13)
    bot = outer[1].subgridspec(2, 1, height_ratios=[1.0, 0.55], hspace=0.06)
    axb = fig.add_subplot(outer[0])
    axc = fig.add_subplot(bot[0])
    axd = fig.add_subplot(bot[1], sharex=axc)

    # inset: apparent sky motion (proper motion + parallax + orbit) with the transits
    axa = axb.inset_axes([0.035, 0.40, 0.20, 0.575])
    tg = np.linspace(t.min() - 20, t.max() + 20, 3000)
    pa, pdd = parallax_factors(tg)
    tau = (tg - T_ASTROM) / 365.25
    ox, oy = orb_xy(tg)
    mx = c[0] + c[2] * tau + c[4] * pa + ox
    my = c[1] + c[3] * tau + c[4] * pdd + oy
    pak, pdk = parallax_factors(t)
    tk = (t - T_ASTROM) / 365.25
    oxk, oyk = orb_xy(t)
    mxk = c[0] + c[2] * tk + c[4] * pak + m.scale * oxk + res * sp
    myk = c[1] + c[3] * tk + c[4] * pdk + m.scale * oyk + res * cp
    axa.plot(mx, my, "-", color=S.C["model"], lw=0.5, zorder=1)
    axa.scatter(mxk, myk, c=year, cmap=cmap, norm=norm, s=3, zorder=2, lw=0)
    axa.invert_xaxis()
    axa.set_aspect("equal", adjustable="datalim")
    axa.tick_params(labelsize=5.5, length=2, which="both")
    axa.set_xlabel(r"$\Delta\alpha^*$ [mas]", fontsize=6, labelpad=1)
    axa.yaxis.tick_right()
    axa.yaxis.set_label_position("right")
    axa.set_ylabel(r"$\Delta\delta$ [mas]", fontsize=6, labelpad=1)
    axa.text(0.06, 0.97, "sky motion\n(PM + $\\varpi$ + orbit)", transform=axa.transAxes, va="top", ha="left",
             fontsize=5.8)
    # colour bar for epoch, to the right of the orbit panel
    cax = axb.inset_axes([1.02, 0.12, 0.025, 0.76])
    cb = fig.colorbar(cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="vertical")
    cb.ax.tick_params(labelsize=6, length=2)
    cb.ax.yaxis.set_major_locator(plt.MultipleLocator(1))
    cb.ax.yaxis.set_minor_locator(plt.NullLocator())
    cb.set_label("epoch", fontsize=7)

    # (b) photocentre orbit
    tt = T_REF + np.linspace(0, P, 400)
    ex, ey = orb_xy(tt)
    K = d["K"]
    a1sini_au = K * P * 86400 / (2 * np.pi) / AU_KM
    plx = c[4] - PLX_BIAS_Z      # zero-point-corrected parallax for the giant's orbit and angular size
    a_g_mas = a1sini_au / np.sin(np.radians(i_deg)) * plx
    gx, gy = ex * a_g_mas / d["alpha"], ey * a_g_mas / d["alpha"]
    axb.plot(gx, gy, "--", color=S.C["giant"], lw=0.7, label="giant's orbit (RVs + $i$ + $\\varpi$)")
    axb.plot(ex, ey, "-", color=S.C["model"], lw=0.9, label="photocentre orbit (fit)")
    # each transit is a 1-D measurement: draw its constraint line (perpendicular to the scan direction) through
    # the model photocentre position shifted by the along-scan residual
    px, py = m.scale * oxk + res * sp, m.scale * oyk + res * cp
    L = 0.22
    segs = np.stack([np.c_[px - L * cp, py + L * sp], np.c_[px + L * cp, py - L * sp]], axis=1)
    axb.add_collection(LineCollection(segs, colors=cmap(norm(year)), lw=0.3, alpha=0.25, zorder=2))
    # phase-binned 2-D positions: in each bin, the transits' along-scan residuals constrain a 2-D offset from
    # the model photocentre at the bin's mean phase: res_k = dx sin(psi_k) + dy cos(psi_k)
    phase = ((t - T_REF) / P) % 1.0
    nbin = 12
    for k in range(nbin):
        q = (phase >= k / nbin) & (phase < (k + 1) / nbin)
        if q.sum() < 3:
            continue
        Xd = np.c_[sp[q], cp[q]] / sig[q, None]
        Cinv = Xd.T @ Xd
        cov = np.linalg.inv(Cinv)
        dxy = cov @ (Xd.T @ (res[q] / sig[q]))
        ph0 = np.angle(np.mean(np.exp(2j * np.pi * phase[q]))) / (2 * np.pi) % 1.0
        x0, y0 = orb_xy(T_REF + ph0 * P)
        x0, y0 = x0 + dxy[0], y0 + dxy[1]
        w_, v_ = np.linalg.eigh(cov)
        ang = np.degrees(np.arctan2(v_[1, 1], v_[0, 1]))
        axb.add_patch(Ellipse((x0, y0), 2 * np.sqrt(w_[1]), 2 * np.sqrt(w_[0]), angle=ang, fc="none",
                              ec="k", lw=0.6, zorder=5))
        axb.plot(x0, y0, "o", ms=2.8, mfc="white", mec="k", mew=0.6, zorder=6)
    axb.plot([], [], "o", ms=2.8, mfc="white", mec="k", mew=0.6, label="phase-binned position (1$\\sigma$)")
    axb.plot(0, 0, "+", color="k", ms=6, mew=0.8, zorder=4)
    # giant's angular size, drawn at the southern end of its orbit
    jmax = np.argmin(gy)
    axb.add_patch(Circle((gx[jmax], gy[jmax]), R_GIANT_AU * plx, fill=False, ls=":", lw=0.6, color=S.C["giant"]))
    axb.annotate("giant's radius\n($R=66\\,R_\\odot$)", (gx[jmax] - 1.05 * R_GIANT_AU * plx, gy[jmax]), fontsize=6,
                 color=S.C["giant"], ha="left", va="center")
    # direction of motion
    j = 100
    axb.annotate("", xy=(ex[j + 8], ey[j + 8]), xytext=(ex[j], ey[j]),
                 arrowprops=dict(arrowstyle="-|>", color="k", lw=0.8, mutation_scale=7))
    lim = 1.15 * max(np.abs(gx).max(), np.abs(gy).max()) + R_GIANT_AU * plx
    axb.set_xlim(lim, -lim)
    axb.set_ylim(-lim, lim)
    axb.set_aspect("equal")
    axb.set_xlabel(r"$\Delta\alpha^*$ [mas]")
    axb.set_ylabel(r"$\Delta\delta$ [mas]")
    axb.legend(loc="lower left", fontsize=6.5)
    axb.text(0.5, 0.985, "(a) photocentre orbit", transform=axb.transAxes, va="top", ha="center", fontsize=8)
    # label with the posterior medians quoted in the text and Table 1 (the curves use the best fit)
    import pandas as pd
    dvm = pd.read_parquet(S.HERE / f"results/derived_{a.tag}.parquet").median()
    axb.text(0.97, 0.97, f"$P={P:.2f}$ d\n$\\alpha={dvm.alpha_mas:.3f}$ mas\n$i={dvm.i_deg:.1f}^\\circ$\n"
             f"$\\Omega={dvm.Omega_deg:.0f}^\\circ$", transform=axb.transAxes, va="top", ha="right", fontsize=7.5)

    # (c) along-scan orbital displacement, (d) O-C
    obs = orb_al + res
    axc.errorbar(year, obs, yerr=sig, fmt="none", ecolor="0.6", elinewidth=0.4, zorder=1)
    axc.scatter(year, obs, c=year, cmap=cmap, norm=norm, s=5, zorder=3, lw=0)
    axc.scatter(year, orb_al, marker="_", color=S.C["model"], s=14, lw=0.7, zorder=2, label="model")
    axc.set_ylabel("AL orbit [mas]")
    axc.axhline(0, color="0.8", lw=0.4, zorder=0)
    axc.legend(loc="upper right", fontsize=6)
    axc.text(0.005, 0.95, "(b)", transform=axc.transAxes, va="top", fontsize=7.5)
    plt.setp(axc.get_xticklabels(), visible=False)
    axd.errorbar(year, res, yerr=sig, fmt="none", ecolor="0.6", elinewidth=0.4)
    axd.scatter(year, res, c=year, cmap=cmap, norm=norm, s=5, lw=0)
    axd.axhline(0, color=S.C["model"], lw=0.5)
    axd.set_ylabel("O$-$C [mas]")
    axd.set_xlabel("year (TCB)")
    axd.text(0.005, 0.92, "(c)", transform=axd.transAxes, va="top", fontsize=7.5)
    print(f"alpha {d['alpha']:.3f} mas, a_giant {a_g_mas:.3f} mas, giant radius {R_GIANT_AU * plx:.3f} mas, "
          f"plx {plx:.3f}, rms O-C {np.std(res):.3f} mas, floor {s_ast:.3f}")
    S.save(fig, "orbit")


if __name__ == "__main__":
    main()
