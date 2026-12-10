"""Decompose T CrB's DR4 epoch XP spectra with a forward-modelled hot component and free reddening.

Model for epoch k (data y_k = epoch spectrum / epoch G flux, internal units, on xp_hotfrac.GRID):

    y_k(u) = sum_j a_kj  Giant_j(u; E)  +  sum_h b_kh  Hot_h(u; E)

* Giant_j: empirical epoch-XP template of giant j (G-normalised), dereddened by its own Gaia GSP-Phot extinction
  (E_j = A0/3.1) and reddened by T CrB's E(B-V) = E, pixel by pixel at lambda(u) (extinction is smooth on the
  scale of the line-spread function). Its G fraction is a_kj * g_j(E), with g_j the change in its G flux.
* Hot_h: physical spectra (Planck continuum at T_hot, hydrogen nebular continuum at 10^4 K, emission-line groups)
  reddened by E, forward-modelled through the DR4 instrument model (xpfwd), and normalised to unit G flux, so
  b_kh is directly the G fraction of component h.

Global (grid): E(B-V), T_hot, and the giant mixture (pass 1: free per epoch; pass 2: the median mixture fixed).
Per epoch: non-negative least squares. f_hot = sum_h b_kh / (sum_j a_kj g_j + sum_h b_kh).

    PYTHONPATH=. python tcrb_paper/scripts/xp_fwdfit.py [--floor 0.02] [--tag fwd]
"""
from __future__ import annotations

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

HERE = X.HERE
GX = F.GX
EGRID = np.round(np.arange(0.0, 0.301, 0.01), 3)
TGRID = [5000, 6500, 8000, 10000, 13000, 17000, 22000, 30000, 50000]
HOT_LINES = ["Halpha", "Balmer", "HeI", "HeII", "OI"]


def u2lam(band, u):
    D = np.load(GX + {"bp": "bp_dr4_v461z-q15", "rp": "rp_dr4_v198u-q18"}[band] + "_dispersion.npz")["data"]
    o = np.argsort(D[1])
    return np.interp(u, D[1][o], D[0][o])


LAMG = np.r_[u2lam("bp", X.GRID["bp"]), u2lam("rp", X.GRID["rp"])]      # wavelength of each grid pixel
KLAMG = F.ccm_odonnell(LAMG)
KLAM = F.ccm_odonnell(F.LAM)


def kappa():
    """Gaia G flux [e-/s] per unit synthetic G flux, from the template stars' mean spectra (xpfwd.g_passband)."""
    cal = pd.read_pickle(HERE / "data/templates/xp_mean_calibrated.pkl")
    src = pd.read_parquet(HERE / "data/cone4deg_merged.parquet").set_index("source_id")
    k = []
    for _, r in cal.iterrows():
        sed = np.interp(F.LAM, np.arange(336, 1021, 1.0), np.asarray(r.flux), left=0, right=0)
        k.append(src.loc[int(r.source_id)].phot_g_mean_flux / F.g_flux(sed))
    return float(np.median(k))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--floor", type=float, default=0.02)
    ap.add_argument("--tag", default="fwd")
    ap.add_argument("--fix-T", type=float, help="fix the hot-continuum temperature")
    ap.add_argument("--fix-E", type=float, help="fix E(B-V)")
    ap.add_argument("--giants", default="all", help="comma-separated giant template source_ids")
    ap.add_argument("--giant-xsl", help="comma-separated XSL ids (data/xsl/xsl_<id>.npz from xsl_merge.py): use these "
                    "physical, unreddened giant spectra, forward-modelled like the hot components, as the giant")
    ap.add_argument("--hot-model", default="bb", choices=["bb", "disc"],
                    help="hot continuum: Planck (grid in T) or steady-state disc (grid in outer-edge T_out)")
    ap.add_argument("--t-star", type=float, default=6.0e5, help="disc T_star [K]")
    ap.add_argument("--mix", default="per-point", choices=["per-point", "fixed"],
                    help="giant mixture: re-derived at every grid point, or derived once at the grid centre")
    a = ap.parse_args()
    D = HERE / "data"
    xp_t = pd.read_parquet(D / "templates/xp_epoch.parquet")
    xp_c = pd.read_parquet(D / "XpEpochSpectrumGoldenSample.parquet")
    ph = pd.read_parquet(D / "templates/epoch_photometry.parquet")
    ap_ = pd.read_parquet(D / "cone4deg_apxp.parquet").set_index("source_id")
    cal = pd.read_pickle(D / "templates/xp_mean_calibrated.pkl").set_index("source_id")
    giants = X.GIANTS if a.giants == "all" else [int(x) for x in a.giants.split(",")]
    global EGRID, TGRID
    if a.hot_model == "disc":
        TGRID = [2000, 3000, 4000, 5000, 6500, 8000, 10000, 15000]
    if a.fix_T:
        TGRID = [a.fix_T]
    if a.fix_E is not None:
        EGRID = np.array([a.fix_E])
    reg = pd.concat([X.regrid(xp_t[xp_t.source_id == s], X.gflux_map(ph, s)) for s in giants], ignore_index=True)
    Gt = np.column_stack([X.template(reg, s)[0] for s in giants])
    Ej = np.array([float(ap_.loc[s].azero_gspphot) / 3.1 for s in giants])
    sedj = [np.interp(F.LAM, np.arange(336, 1021, 1.0), np.asarray(cal.loc[s].flux), left=0, right=0) for s in giants]
    tc = X.regrid(xp_c, X.gflux_map(ph, X.TCRB))
    Y = np.stack(tc.y.values)
    SIG = np.sqrt(np.stack(tc.e.values) ** 2 + (a.floor * np.abs(Y)) ** 2)
    kap = kappa()
    neb = F.nebular_h()
    lines = {g: F.line_group(g) for g in HOT_LINES}
    xsl = None
    if a.giant_xsl:
        ids = a.giant_xsl.split(",")
        xsl = [np.load(D / f"xsl/xsl_{i}.npz")["flux"] for i in ids]
        giants, Ej = ids, np.zeros(len(ids))           # nearby XSL giants: intrinsic (unreddened) spectra
    print(f"{len(Y)} epochs; giant template E(B-V) from GSP-Phot: {dict(zip(giants, Ej.round(3)))}; kappa {kap:.3e}")

    def components(E, T):
        red = 10 ** (-0.4 * E * KLAM)
        cont = F.disc(T, a.t_star) if a.hot_model == "disc" else F.planck(T)
        hot = {"continuum": cont, "nebular": neb, **lines}
        H = []
        for name, sed in hot.items():
            s = sed * red
            v = F.on_grid(s, X.GRID) / (kap * F.g_flux(s))
            H.append(v)
        giant_cols, gfac = [], []
        if xsl is not None:                            # physical giant spectra through the same forward model
            for sed in xsl:
                s = sed * red
                giant_cols.append(F.on_grid(s, X.GRID) / (kap * F.g_flux(s)))
                gfac.append(1.0)
            return np.column_stack(giant_cols), np.array(gfac), np.column_stack(H), list(hot)
        for j in range(len(giants)):
            dE = E - Ej[j]
            giant_cols.append(Gt[:, j] * 10 ** (-0.4 * dE * KLAMG))
            gfac.append(F.g_flux(sedj[j] * 10 ** (-0.4 * dE * KLAM)) / F.g_flux(sedj[j]))
        return np.column_stack(giant_cols), np.array(gfac), np.column_stack(H), list(hot)

    def fit_all(E, T, mix=None):
        Gc, gfac, Hc, hnames = components(E, T)
        if mix is not None:
            Gc = (Gc @ mix)[:, None]
            gfac = np.array([gfac @ mix])
        M = np.column_stack([Gc, Hc])
        chi, coefs = 0.0, []
        for y, s in zip(Y, SIG):
            c, r = nnls(M / s[:, None], y / s)
            chi += r ** 2
            coefs.append(c)
        return chi, np.array(coefs), gfac, Gc.shape[1], hnames, M

    # at every grid point: pass 1 with the giant mixture free per epoch, then the median mixture fixed (pass 2)
    def mix_at(E, T):
        _, C1, _, ng, _, _ = fit_all(E, T)
        m_ = np.median(C1[:, :ng] / np.maximum(C1[:, :ng].sum(1, keepdims=True), 1e-12), 0)
        if not np.isfinite(m_).all() or m_.sum() <= 0:       # median mixture empty: fall back to the mean usage
            m_ = C1[:, :ng].sum(0)
        if m_.sum() <= 0:
            m_ = np.ones(ng)
        return m_ / m_.sum()
    grid = np.full((len(EGRID), len(TGRID)), np.nan)
    fgrid = np.full_like(grid, np.nan)
    mixes = {}
    mx_fixed = mix_at(float(EGRID[len(EGRID) // 2]), TGRID[len(TGRID) // 2]) if a.mix == "fixed" else None
    for i, E in enumerate(EGRID):
        for k, T in enumerate(TGRID):
            mx = mx_fixed if mx_fixed is not None else mix_at(E, T)
            chi_, C_, gf_, _, _, _ = fit_all(E, T, mx)
            grid[i, k] = chi_
            hot_ = C_[:, 1:].sum(1)
            fgrid[i, k] = float(np.sum(hot_) / np.sum(C_[:, 0] * gf_[0] + hot_))
            mixes[(i, k)] = mx
    i0, k0 = np.unravel_index(np.nanargmin(grid), grid.shape)
    Ebest, Tbest = float(EGRID[i0]), TGRID[k0]
    mix = mixes[(i0, k0)]
    np.save(HERE / f"results/xp_fwd_fhotgrid_{a.tag}.npy", fgrid)
    chi, C, gfac, ng, hnames, M = fit_all(Ebest, Tbest, mix)
    giantG = C[:, 0] * gfac[0]
    hotG = C[:, 1:].sum(1)
    tot = giantG + hotG
    res = tc[["transit_id", "jd", "gflux"]].copy()
    res["f_hot"] = hotG / tot
    res["closure"] = tot
    for j, nme in enumerate(hnames):
        res[f"G_{nme}"] = C[:, 1 + j]
    res["chi2"] = [np.sum(((y - M @ c) / s) ** 2) for y, s, c in zip(Y, SIG, C)]
    # hot fraction at the RVS band (pixels with 850 < lambda < 870 nm, RP), in data space
    w860 = (LAMG > 850) & (LAMG < 870) & (np.arange(len(LAMG)) >= len(X.GRID["bp"]))
    res["f_860"] = [float((M[w860, 1:] @ c[1:]).sum() / (M[w860] @ c).sum()) for c in C]
    res["year"] = 2000 + (res.jd - 2451544.5) / 365.25
    res.to_csv(HERE / f"results/xp_hotfrac_{a.tag}.csv", index=False)
    # profiles (delta chi2 relative to the minimum; chi2 per pixel is >> 1, so scale by the reduced chi2)
    npix = Y.size
    nu = npix - len(Y) * M.shape[1]
    red = grid.min() / nu
    profE = (grid.min(1) - grid.min()) / red
    profT = (grid.min(0) - grid.min()) / red
    q = lambda v: np.percentile(v, [16, 50, 84]).round(4).tolist()  # noqa: E731
    summ = {"tag": a.tag, "hot_model": a.hot_model, "t_star": a.t_star, "mix_mode": a.mix,
            "E_BV_best": Ebest, "T_hot_best": Tbest, "giant_mix": dict(zip(map(str, giants), mix.round(3).tolist())),
            "giant_E_gspphot": dict(zip(map(str, giants), Ej.round(3).tolist())),
            "chi2_per_pix": float(chi / npix), "reduced_chi2": float(red),
            "profile_E": dict(zip(EGRID.tolist(), profE.round(2).tolist())),
            "profile_T": dict(zip(map(str, TGRID), profT.round(2).tolist())),
            "f_hot_pc": q(res.f_hot), "f_hot_flux_weighted": float((hotG * res.gflux).sum() / (tot * res.gflux).sum()),
            "closure_pc": q(res.closure), "f_860_mean": float(res.f_860.mean()),
            "f_hot_by_year": res.groupby(res.year.astype(int)).f_hot.median().round(4).to_dict(),
            "hot_components_median_G_fraction": {n: float(np.median(res[f"G_{n}"])) for n in hnames}}
    (HERE / f"results/xp_hotfrac_{a.tag}.json").write_text(json.dumps(summ, indent=1))
    np.save(HERE / f"results/xp_fwd_grid_{a.tag}.npy", grid)
    print(json.dumps({k: v for k, v in summ.items() if k not in ("profile_E", "profile_T")}, indent=1))
    within = [e for e, d in zip(EGRID, profE) if d < 1] if len(EGRID) > 1 else []
    print("E(B-V) with delta chi2 < 1 (scaled):", (min(within), max(within)) if within else None)
    print("profile T:", summ["profile_T"])


if __name__ == "__main__":
    main()
