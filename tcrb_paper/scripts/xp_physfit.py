"""XP decomposition with a physical accretion disc and a giant of free intrinsic colour (T_eff), with a T_eff prior.

Per epoch k (data y_k = epoch XP spectrum / epoch G flux, on xp_hotfrac.GRID), model:
  y_k = a_k * Giant(c) + f_disc(Mdot_k) * Disc(Mdot_k) + b_k * Nebular + sum_g l_gk * Lines_g
* Giant(c): empirical M-giant family of intrinsic colour c = BP-RP (giant_family.py: nearby, unreddened giants,
  Gaia DR4 XP), reddened by E(B-V) of T CrB and forward-modelled through the DR4 XP instrument model. c is global.
* Disc: optically thick, steady-state, viscously heated disc around the WD, from R_WD to r_out, at inclination i and
  distance d (all fixed), reddened. Its absolute flux, hence its share f_disc of the epoch's G-band light, follows
  from Mdot_k (no free normalisation): f_disc = kappa * g_flux(disc) / G_k, with kappa [e-/s per synthetic G flux].
* Nebular continuum and emission-line groups: as in xp_fwdfit.py, free non-negative amplitudes.
Per epoch, Mdot_k is found on a grid; the giant, nebular and line amplitudes are linear (NNLS). The global c is
found on a grid, with chi2 scaled by the reduced chi2 (model-limited fits) and a Gaussian prior on T_eff mapped to c
through the M3+ T_eff-colour relation of the family stars.

    PYTHONPATH=. python tcrb_paper/scripts/xp_physfit.py [--rout 28] [--mwd 1.27] [--prior-teff 3460 --prior-sig 100]
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

sys.path.insert(0, str(Path(__file__).parent))
import xp_hotfrac as X  # noqa: E402
import xpfwd as F  # noqa: E402
from xp_fwdfit import HOT_LINES, KLAM, LAMG, kappa  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
G, SIGMA, MSUN, RSUN, YR, PC = 6.674e-11, 5.6704e-8, 1.989e30, 6.957e8, 3.156e7, 3.0857e16
TEFF_C = (-438.0, 4784.0)                # T_eff = a c + b for the family's M3+ stars (giant_family.py, c >= 2.4)


def r_wd(m):
    """Nauenberg (1972) white-dwarf radius [m] for mass m [Msun]."""
    mu = m / 1.44
    return 0.0112 * RSUN * np.sqrt(mu ** (-2 / 3) - mu ** (2 / 3))


def disc_flux(mdot_msun_yr, m_wd, r_out_rsun, incl_deg, d_pc, n=600):
    """Observed F_lambda [W m^-2 nm^-1] of a steady-state disc on xpfwd.LAM (no limb darkening)."""
    M, R = m_wd * MSUN, r_wd(m_wd)
    mdot = mdot_msun_yr * MSUN / YR
    r = np.logspace(np.log10(R * 1.0001), np.log10(r_out_rsun * RSUN), n)
    T = (3 * G * M * mdot / (8 * np.pi * SIGMA * r ** 3) * (1 - np.sqrt(R / r))) ** 0.25
    B = F.planck(T[:, None], F.LAM[None, :])                  # W m^-2 nm^-1 sr^-1
    dA = 2 * np.pi * r * np.gradient(r)
    return np.cos(np.radians(incl_deg)) / (d_pc * PC) ** 2 * (B * dA[:, None]).sum(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--E", type=float, default=0.10)
    ap.add_argument("--mwd", type=float, default=1.27)
    ap.add_argument("--rout", type=float, default=28.0, help="disc outer radius [Rsun] (circularisation ~28)")
    ap.add_argument("--incl", type=float, default=67.6)
    ap.add_argument("--dist", type=float, default=904.0)
    ap.add_argument("--prior-teff", type=float, default=3460.0)
    ap.add_argument("--prior-sig", type=float, default=100.0, help="T_eff prior sigma [K]; 0 = no prior")
    ap.add_argument("--floor", type=float, default=0.02)
    ap.add_argument("--tag", default="phys")
    ap.add_argument("--disc-mode", default="physical", choices=["physical", "free", "bb"],
                    help="physical: absolute steady-state disc set by Mdot (per epoch); free: phenomenological disc "
                         "shape (xpfwd.disc, global T_out) with a free non-negative amplitude per epoch; bb: a "
                         "blackbody of global temperature (--tgrid) with a free amplitude per epoch, reported as a "
                         "projected radius at --dist")
    ap.add_argument("--t-star", type=float, default=6.0e5, help="free mode: disc T_star [K] (shape only)")
    ap.add_argument("--tgrid", default="2000,3000,4000,5000,6500,8000,10000,15000",
                    help="free mode: grid of disc outer-edge temperatures T_out [K]")
    ap.add_argument("--giant-star", type=int, default=0,
                    help="free/bb mode: use this family star's own SED (shifted along the family relation to the trial "
                         "colour) instead of the family mean, to test giant-to-giant differences at fixed colour")
    ap.add_argument("--extra-bb", type=float, default=0.0,
                    help="free mode: add a featureless blackbody of this temperature [K] with a free amplitude")
    a = ap.parse_args()
    if a.disc_mode in ("free", "bb"):
        return main_free(a)
    D = HERE / "data"
    fam = np.load(D / "templates/giant_family.npz")
    xp_c = pd.read_parquet(D / "XpEpochSpectrumGoldenSample.parquet")
    ph = pd.read_parquet(D / "templates/epoch_photometry.parquet")
    tc = X.regrid(xp_c, X.gflux_map(ph, X.TCRB))
    Y = np.stack(tc.y.values)
    SIG = np.sqrt(np.stack(tc.e.values) ** 2 + (a.floor * np.abs(Y)) ** 2)
    gk = tc.gflux.values
    kap = kappa()
    red = 10 ** (-0.4 * a.E * KLAM)

    def unit(sed):
        s = sed * red
        return F.on_grid(s, X.GRID) / (kap * F.g_flux(s))

    hot = {"nebular": F.nebular_h(), **{g: F.line_group(g) for g in HOT_LINES}}
    H = np.column_stack([unit(v) for v in hot.values()])
    hnames = list(hot)
    # disc on an Mdot grid: unit-G shape and G-band flux [e-/s]
    lmd = np.arange(-10.0, -5.49, 0.05)
    Dsh, Dg = [], []
    for lm in lmd:
        s = disc_flux(10 ** lm, a.mwd, a.rout, a.incl, a.dist) * red
        Dsh.append(F.on_grid(s, X.GRID) / (kap * F.g_flux(s)))
        Dg.append(kap * F.g_flux(s))
    Dsh, Dg = np.array(Dsh), np.array(Dg)
    cgrid = np.round(np.arange(2.30, 3.151, 0.025), 3)

    def giant(c):
        return unit(np.exp(np.array([np.polyval(fam["coef"][:, k], c) for k in range(len(F.LAM))])))

    def fit_epochs(c):
        Gc = giant(c)
        M = np.column_stack([Gc, H])
        chi, out = 0.0, []
        for y, s, g in zip(Y, SIG, gk):
            best = None
            for j in range(len(lmd)):
                fd = Dg[j] / g
                rr = y - fd * Dsh[j]
                coef, rn = nnls(M / s[:, None], rr / s)
                if best is None or rn < best[0]:
                    best = (rn, j, fd, coef)
            chi += best[0] ** 2
            out.append(best)
        return chi, out, M

    chis = {}
    for c in cgrid:
        chis[c] = fit_epochs(c)[0]
        print(f"c={c:.3f} T_eff~{TEFF_C[0] * c + TEFF_C[1]:.0f} chi2/pix={chis[c] / Y.size:.3f}", flush=True)
    npar = 1 + 1 + H.shape[1]
    redchi = min(chis.values()) / (Y.size - len(Y) * npar)
    teff = TEFF_C[0] * cgrid + TEFF_C[1]
    dchi = np.array([chis[c] for c in cgrid]) / redchi
    pri = ((teff - a.prior_teff) / a.prior_sig) ** 2 if a.prior_sig > 0 else np.zeros_like(teff)
    post = dchi + pri
    c_ml, c_map = float(cgrid[np.argmin(dchi)]), float(cgrid[np.argmin(post)])
    w = np.exp(-0.5 * (post - post.min()))
    w /= w.sum()
    c_mean = float(np.sum(w * cgrid))
    c_sd = float(np.sqrt(np.sum(w * (cgrid - c_mean) ** 2)))
    _, best, M = fit_epochs(c_map)
    rows = []
    for (rn, j, fd, coef), (_, r) in zip(best, tc.iterrows()):
        hotG = fd + coef[1:].sum()
        rows.append(dict(transit_id=r.transit_id, jd=r.jd, gflux=r.gflux, lmdot=lmd[j], f_disc=fd,
                         f_nebular=coef[1], f_lines=coef[2:].sum(), f_giant=coef[0], f_hot=hotG / (coef[0] + hotG),
                         closure=coef[0] + hotG, chi2=rn ** 2,
                         at_grid_edge=bool(j in (0, len(lmd) - 1))))
    res = pd.DataFrame(rows)
    res["year"] = 2000 + (res.jd - 2451544.5) / 365.25
    res.to_csv(HERE / f"results/xp_physfit_{a.tag}.csv", index=False)
    fw = float((res.f_hot * res.closure * res.gflux).sum() / (res.closure * res.gflux).sum())
    md = 10 ** res.lmdot
    summ = {"tag": a.tag, "E_BV": a.E, "m_wd": a.mwd, "r_wd_km": r_wd(a.mwd) / 1e3, "r_out_rsun": a.rout,
            "incl": a.incl, "dist_pc": a.dist, "prior_teff": a.prior_teff, "prior_sig": a.prior_sig,
            "c_ml": c_ml, "c_map": c_map, "c_mean": c_mean, "c_sd": c_sd,
            "teff_ml": TEFF_C[0] * c_ml + TEFF_C[1], "teff_map": TEFF_C[0] * c_map + TEFF_C[1],
            "chi2_per_pix": float(chis[c_map] / Y.size), "reduced_chi2": float(redchi),
            "profile_c": {str(c): round(float(v - dchi.min()), 2) for c, v in zip(cgrid, dchi)},
            "f_hot_flux_weighted": fw, "f_hot_pc": np.percentile(res.f_hot, [16, 50, 84]).round(4).tolist(),
            "f_disc_median": float(res.f_disc.median()), "f_nebular_median": float(res.f_nebular.median()),
            "f_lines_median": float(res.f_lines.median()),
            "mdot_msun_yr_pc": np.percentile(md, [16, 50, 84]).tolist(),
            "mdot_by_year": res.groupby(res.year.astype(int)).lmdot.median().round(2).to_dict(),
            "f_hot_by_year": res.groupby(res.year.astype(int)).f_hot.median().round(4).to_dict(),
            "n_mdot_at_grid_edge": int(res.at_grid_edge.sum())}
    (HERE / f"results/xp_physfit_{a.tag}.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps({k: v for k, v in summ.items() if k != "profile_c"}, indent=1))


def main_free(a):
    """Phenomenological disc (free amplitude, global outer-edge temperature as a shape parameter) + giant family of
    free intrinsic colour c (global) + nebular continuum and lines; all amplitudes linear (NNLS) per epoch."""
    D = HERE / "data"
    fam = np.load(D / "templates/giant_family.npz")
    xp_c = pd.read_parquet(D / "XpEpochSpectrumGoldenSample.parquet")
    ph = pd.read_parquet(D / "templates/epoch_photometry.parquet")
    tc = X.regrid(xp_c, X.gflux_map(ph, X.TCRB))
    Y = np.stack(tc.y.values)
    SIG = np.sqrt(np.stack(tc.e.values) ** 2 + (a.floor * np.abs(Y)) ** 2)
    kap = kappa()
    red = 10 ** (-0.4 * a.E * KLAM)

    def unit(sed):
        s = sed * red
        return F.on_grid(s, X.GRID) / (kap * F.g_flux(s))

    hot = {"nebular": F.nebular_h(), **{g: F.line_group(g) for g in HOT_LINES}}
    if a.extra_bb > 0:
        hot["bb"] = F.planck(a.extra_bb)
    H = np.column_stack([unit(v) for v in hot.values()])
    hnames = list(hot)
    featureless = [n in ("nebular", "bb") for n in hnames]      # no lines inside the RVS window
    tgrid = [int(t) for t in a.tgrid.split(",")]
    Dsed = {T: (F.planck(T) if a.disc_mode == "bb" else F.disc(T, a.t_star)) for T in tgrid}
    Dcols = {T: unit(v) for T, v in Dsed.items()}
    cgrid = np.round(np.arange(2.30, 3.151, 0.025), 3)
    fammean = lambda c: np.array([np.polyval(fam["coef"][:, k], c) for k in range(len(F.LAM))])  # noqa: E731
    if a.giant_star:
        i = int(np.where(fam["source_id"] == a.giant_star)[0][0])
        own, ci = fam["seds"][i], float(fam["c"][i])
        Gsed = {c: own * np.exp(fammean(c) - fammean(ci)) for c in cgrid}
    else:
        Gsed = {c: np.exp(fammean(c)) for c in cgrid}
    Gcols = {c: unit(v) for c, v in Gsed.items()}
    wr = (F.LAM >= 846) & (F.LAM <= 870)

    def rvs_mean(sed):     # mean flux density in the RVS window per unit-G component (true SED, reddened)
        s = sed * red
        return float(s[wr].mean() / (kap * F.g_flux(s)))

    def fit(c, T):
        M = np.column_stack([Gcols[c], Dcols[T], H])
        chi, C = 0.0, []
        for y, s in zip(Y, SIG):
            coef, rn = nnls(M / s[:, None], y / s)
            chi += rn ** 2
            C.append(coef)
        return chi, np.array(C), M

    chi = np.array([[fit(c, T)[0] for T in tgrid] for c in cgrid])
    npar = 2 + H.shape[1]
    redchi = chi.min() / (Y.size - len(Y) * npar)
    teff = TEFF_C[0] * cgrid + TEFF_C[1]
    pri = ((teff - a.prior_teff) / a.prior_sig) ** 2 if a.prior_sig > 0 else np.zeros_like(teff)
    post = chi / redchi + pri[:, None]
    i0, k0 = np.unravel_index(np.argmin(post), post.shape)
    c_best, T_best = float(cgrid[i0]), tgrid[k0]
    _, C, M = fit(c_best, T_best)
    res = tc[["transit_id", "jd", "gflux"]].copy()
    res["f_giant"] = C[:, 0]
    res["G_continuum"] = C[:, 1]
    for j, n in enumerate(hnames):
        res[f"G_{n}"] = C[:, 2 + j]
    hotG = C[:, 1:].sum(1)
    res["f_hot"] = hotG / (C[:, 0] + hotG)
    res["closure"] = C[:, 0] + hotG
    res["chi2"] = [np.sum(((y - M @ cc) / s) ** 2) for y, s, cc in zip(Y, SIG, C)]
    w860 = (LAMG > 850) & (LAMG < 870) & (np.arange(len(LAMG)) >= len(X.GRID["bp"]))
    res["f_860"] = [float((M[w860, 1:] @ cc[1:]).sum() / (M[w860] @ cc).sum()) for cc in C]
    # featureless hot fraction of the true SED in the RVS window (846-870 nm), for the RVS veiling test
    ug, ud = rvs_mean(Gsed[c_best]), rvs_mean(Dsed[T_best])
    uh = np.array([rvs_mean(v) if fl else 0.0 for v, fl in zip(hot.values(), featureless)])
    hot_r = C[:, 1] * ud + C[:, 2:] @ uh
    res["f_rvs_sed"] = hot_r / (hot_r + C[:, 0] * ug)
    if a.disc_mode == "bb":
        # F_lambda = pi B_lambda (R/d)^2 for a sphere of radius R (equivalently, projected area pi R^2)
        bg = kap * F.g_flux(F.planck(T_best) * red)              # G flux [e-/s] of B_lambda (per sr), reddened
        rd2 = res.G_continuum.values * res.gflux.values / (np.pi * bg)
        res["R_proj_rsun"] = np.sqrt(np.clip(rd2, 0, None)) * a.dist * PC / RSUN
        res["L_bb_lsun"] = 4 * np.pi * (res.R_proj_rsun * RSUN) ** 2 * SIGMA * T_best ** 4 / 3.828e26
    res["year"] = 2000 + (res.jd - 2451544.5) / 365.25
    res.to_csv(HERE / f"results/xp_hotfrac_{a.tag}.csv", index=False)
    fw = float((res.f_hot * res.closure * res.gflux).sum() / (res.closure * res.gflux).sum())
    prof_c = (post.min(1) - post.min())
    prof_T = (post.min(0) - post.min())
    summ = {"tag": a.tag, "disc_mode": a.disc_mode, "E_BV_best": a.E, "T_hot_best": T_best, "t_star": a.t_star,
            "c_best": c_best, "teff_giant": float(TEFF_C[0] * c_best + TEFF_C[1]),
            "prior_teff": a.prior_teff, "prior_sig": a.prior_sig,
            "chi2_per_pix": float(chi[i0, k0] / Y.size), "reduced_chi2": float(redchi),
            "profile_c": {str(c): round(float(v), 1) for c, v in zip(cgrid, prof_c)},
            "profile_T": {str(T): round(float(v), 1) for T, v in zip(tgrid, prof_T)},
            "f_hot_flux_weighted": fw, "f_hot_pc": np.percentile(res.f_hot, [16, 50, 84]).round(4).tolist(),
            "closure_pc": np.percentile(res.closure, [16, 50, 84]).round(4).tolist(),
            "f_860_mean": float(res.f_860.mean()), "f_rvs_sed_mean": float(res.f_rvs_sed.mean()),
            "extra_bb": a.extra_bb, "tgrid": tgrid,
            **({"R_proj_rsun_pc": np.percentile(res.R_proj_rsun, [16, 50, 84]).round(3).tolist(),
                "L_bb_lsun_pc": np.percentile(res.L_bb_lsun, [16, 50, 84]).round(2).tolist(),
                "R_proj_rsun_by_year": res.groupby(res.year.astype(int)).R_proj_rsun.median().round(3).to_dict(),
                "dist_pc": a.dist} if a.disc_mode == "bb" else {}),
            "f_hot_by_year": res.groupby(res.year.astype(int)).f_hot.median().round(4).to_dict(),
            "hot_components_median_G_fraction": {"continuum": float(res.G_continuum.median()),
                                                 **{n: float(res[f"G_{n}"].median()) for n in hnames}},
            "giant_mix": {"family_c": c_best, **({"star": a.giant_star} if a.giant_star else {})}}
    (HERE / f"results/xp_hotfrac_{a.tag}.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps({k: v for k, v in summ.items() if k not in ("profile_c",)}, indent=1))
    print("profile_c (scaled):", {k: v for k, v in summ["profile_c"].items() if v < 200})


if __name__ == "__main__":
    main()
