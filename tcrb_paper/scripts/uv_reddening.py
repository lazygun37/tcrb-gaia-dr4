"""E(B-V) toward T CrB from the 2175 A extinction bump in HST/STIS E140M+E230M spectra (programme 16486).

Data: HASP visit coadds in data/hst (visit 02, 2022-03-11, FUV+NUV; visit 52, 2022-09-09, NUV only). Visit 51
(2022-07-30) is excluded from the NUV: its flux is ~50x too low (target offset; Luna et al. 2026).

Continuum: the spectrum is binned (20 or 30 A) after masking known emission lines and Fe II blends; in each bin
the continuum is the median of the unmasked pixels (or, as a variant, their 2.5-sigma-clipped median), with an
error from the bin scatter plus a 3 per cent floor. (Until 6 Dec 2026 a low percentile was used as a "lower
envelope"; after masking, the pixel distributions are symmetric, and a low percentile is biased low by an amount
that depends on the per-pixel S/N, which tilts the continuum: see scripts/uv_envelope_test.py and RESULTS.md.) Model: F(lambda) = C(lambda) 10^(-0.4 E(B-V) k(lambda)), k = CCM89 (with its far-UV term), R_V
= 3.1. Intrinsic C: power law, or power law with curvature in log lambda. Systematics: continuum model,
fitted range, envelope (median or clipped median), bin width, visit.

    python tcrb_paper/scripts/uv_reddening.py
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parents[1]
D = HERE / "data/hst"
VISITS = {"visit02": "hst_16486_stis_visit02-v-t-crb_e140m-e230m_oeiv02_cspec.fits",
          "visit52": "hst_16486_stis_visit51-v-t-crb_e230m_oeiv52_cspec.fits"}
# emission lines common in symbiotic / nova-like UV spectra [A, vacuum]; masked +- half-width
LINES = {1175.7: 6, 1206.5: 6, 1215.7: 25, 1238.8: 6, 1242.8: 6, 1302.2: 6, 1306.0: 6, 1334.5: 6, 1335.7: 6,
         1393.8: 8, 1402.8: 8, 1406.0: 6, 1486.5: 6, 1548.2: 10, 1550.8: 10, 1640.4: 10, 1660.8: 6, 1666.2: 6,
         1750.0: 8, 1808.0: 6, 1816.9: 6, 1854.7: 6, 1862.8: 6, 1892.0: 6, 1908.7: 8, 2297.6: 6, 2321.7: 6,
         2325.4: 8, 2334.0: 8, 2471.0: 6, 2511.0: 6, 2733.3: 6, 2796.4: 15, 2803.5: 15, 2852.1: 6, 2945.1: 6,
         3023.5: 6, 3133.8: 6}
FEII = [(2320, 2420), (2580, 2640), (2730, 2760)]       # Fe II UV1/UV2/UV62-63 complexes


def ccm(lam_a, rv=3.1):
    """A(lambda)/E(B-V), CCM89 with O'Donnell 1994 optical; valid 0.3-10 1/um (here 1100-11000 A)."""
    x = 1e4 / np.asarray(lam_a, float)
    a, b = np.zeros_like(x), np.zeros_like(x)
    ir = x < 1.1
    a[ir], b[ir] = 0.574 * x[ir] ** 1.61, -0.527 * x[ir] ** 1.61
    op = (x >= 1.1) & (x < 3.3)
    y = x[op] - 1.82
    a[op] = (1 + 0.104 * y - 0.609 * y ** 2 + 0.701 * y ** 3 + 1.137 * y ** 4 - 1.718 * y ** 5 - 0.827 * y ** 6
             + 1.647 * y ** 7 - 0.505 * y ** 8)
    b[op] = (1.952 * y + 2.908 * y ** 2 - 3.989 * y ** 3 - 7.985 * y ** 4 + 11.102 * y ** 5 + 5.491 * y ** 6
             - 10.805 * y ** 7 + 3.347 * y ** 8)
    uv = x >= 3.3
    xu = x[uv]
    fa = np.where(xu >= 5.9, -0.04473 * (xu - 5.9) ** 2 - 0.009779 * (xu - 5.9) ** 3, 0.0)
    fb = np.where(xu >= 5.9, 0.2130 * (xu - 5.9) ** 2 + 0.1207 * (xu - 5.9) ** 3, 0.0)
    a[uv] = 1.752 - 0.316 * xu - 0.104 / ((xu - 4.67) ** 2 + 0.341) + fa
    b[uv] = -3.090 + 1.825 * xu + 1.206 / ((xu - 4.62) ** 2 + 0.263) + fb
    return rv * (a + b / rv)


# Error of a bin's continuum level: robust standard error of the median times ERR_SCALE (default 2.5, an empirical
# allowance for correlated pixels and residual line contamination), plus 3 per cent of the flux in quadrature.
# --err-scale tests the sensitivity of the adopted E(B-V) to this choice (revision, 15 Dec 2026).
ERR_SCALE = 2.5


def load(name):
    d = fits.open(D / VISITS[name])[1].data
    w, f, e = (np.asarray(d[c][0], float) for c in ("WAVELENGTH", "FLUX", "ERROR"))
    ok = np.isfinite(f) & (e > 0)
    return w[ok], f[ok], e[ok]


def continuum(w, f, binw, env, lo, hi):
    m = (w > lo) & (w < hi)
    for lc, hw in LINES.items():
        m &= np.abs(w - lc) > hw
    for a, b in FEII:
        m &= ~((w > a) & (w < b))
    edges = np.arange(lo, hi + binw, binw)
    xs, ys, es = [], [], []
    for a, b in zip(edges[:-1], edges[1:]):
        s = m & (w >= a) & (w < b)
        if s.sum() < 0.3 * binw / np.median(np.diff(w)):
            continue
        v = f[s]
        if env == "clip":                         # iterative 2.5-sigma clipping about the median
            k = np.ones(len(v), bool)
            for _ in range(5):
                med = np.median(v[k])
                k = np.abs(v - med) < 2.5 * 1.4826 * np.median(np.abs(v[k] - med))
            v = v[k]
        c = np.median(v)
        sc = 1.4826 * np.median(np.abs(v - np.median(v))) / np.sqrt(len(v)) * ERR_SCALE
        xs.append(np.mean(w[s]))
        ys.append(c)
        es.append(np.hypot(sc, 0.03 * c))
    return np.array(xs), np.array(ys), np.array(es)


def fit(x, y, e, model):
    lx = np.log(x / 2200.0)

    def resid(p):
        E, ln0, beta = p[:3]
        curv = p[3] if model == "curved" else 0.0
        C = np.exp(ln0 + beta * lx + curv * lx ** 2)
        return (y - C * 10 ** (-0.4 * E * ccm(x))) / e

    p0 = [0.1, np.log(np.median(y)), -1.0] + ([0.0] if model == "curved" else [])
    r = least_squares(resid, p0)
    J = r.jac
    cov = np.linalg.inv(J.T @ J) * max(1.0, (r.fun @ r.fun) / (len(x) - len(p0)))
    return r.x[0], np.sqrt(cov[0, 0]), float(r.fun @ r.fun) / (len(x) - len(p0)), r.x


def main():
    global ERR_SCALE
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--err-scale", type=float, default=2.5)
    ap.add_argument("--tag", default="", help="output suffix (default outputs are written only without it)")
    a = ap.parse_args()
    ERR_SCALE = a.err_scale
    rows = []
    grid = itertools.product(VISITS, ("powerlaw", "curved"), ((1250, 3100), (1600, 3100), (1700, 2900)),
                             (20, 30), ("median", "clip"))
    for v, model, (lo, hi), binw, env in grid:
        w, f, e = load(v)
        lo_eff = max(lo, w.min() + 5)
        x, y, er = continuum(w, f, binw, env, lo_eff, min(hi, w.max() - 5))
        if len(x) < 15:
            continue
        E, sE, chi, p = fit(x, y, er, model)
        rows.append(dict(visit=v, model=model, range=f"{int(lo_eff)}-{hi}", bin=binw, env=env, E=E, sE=sE,
                         chi2nu=chi, beta=p[2], n=len(x)))
    import pandas as pd
    t = pd.DataFrame(rows)
    pd.set_option("display.width", 200)
    print(t.round(3).to_string(index=False))
    t = t.drop_duplicates(subset=["visit", "model", "range", "bin", "env"]).reset_index(drop=True)
    good = t[t.chi2nu < 3.5]
    summ = {"E_median_all": float(t.E.median()), "E_range_all": [float(t.E.min()), float(t.E.max())],
            "E_median_good_fits": float(good.E.median()) if len(good) else None,
            "E_16_84_good": np.percentile(good.E, [16, 84]).tolist() if len(good) else None,
            "typical_stat_err": float(t.sE.median()), "n_variants": int(len(t)), "n_good": int(len(good)),
            "err_scale": ERR_SCALE,
            "n_good_per_visit": {str(k): int(v) for k, v in good.visit.value_counts().items()},
            "E_median_per_visit_good": {str(k): float(v) for k, v in good.groupby("visit").E.median().items()},
            "E_visits_equal_weight": float(good.groupby("visit").E.median().mean()) if len(good) else None}
    print(json.dumps(summ, indent=1))
    sfx = f"_{a.tag}" if a.tag else ""
    t.to_csv(HERE / f"results/uv_reddening_variants{sfx}.csv", index=False)
    (HERE / f"results/uv_reddening{sfx}.json").write_text(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
