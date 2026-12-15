"""Forward model of Gaia DR4 XP spectra: physical spectra -> internally calibrated sampled spectra.

GaiaXPy's DR4 simulator (instrument response, dispersion, line-spread function) maps a spectrum F_lambda
[W m^-2 nm^-1] onto XP coefficients, and gaiaxpy.convert maps those onto internally calibrated sampled spectra in
pseudo-wavelength, the units of the epoch spectra. Both steps are linear, so we tabulate the response once: one
unit spectrum per 1-nm bin on 300-1200 nm (901 spectra, one batched simulate call), giving a matrix R with
forward(F) = F @ R.

Also here: the Cardelli, Clayton & Mathis (1989) extinction law with O'Donnell (1994) optical coefficients,
the official Gaia DR4 G passband (v3.5; data/passbands, with an approximate fallback), and the hot-component
spectra (Planck continuum, steady-state disc, hydrogen nebular continuum, emission lines).

    PYTHONPATH=. python tcrb_paper/scripts/xpfwd.py build      # tabulate the response matrix (~1 min)
    PYTHONPATH=. python tcrb_paper/scripts/xpfwd.py test       # round-trip test on T CrB's mean spectrum
"""
from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
RESP = HERE / "data/xpcal/xp_response_dr4.npz"
LAM = np.arange(300.0, 1201.0, 1.0)              # model wavelength grid [nm]
GX = str(Path(__import__("gaiaxpy").__file__).parent / "config/calibrator_config/dr4/basic") + "/"  # GaiaXPy's DR4 calibration files
H, C, KB = 6.62607015e-34, 2.99792458e8, 1.380649e-23


# --------------------------------------------------------------------------- response matrix
def build():
    from gaiaxpy import convert, simulate
    unit = 1e-15                                  # W m^-2 nm^-1, keeps the simulator in a normal flux regime
    F = [np.where(np.arange(len(LAM)) == j, unit, 0.0) for j in range(len(LAM))]
    df = pd.DataFrame({"source_id": np.arange(len(LAM)) + 1, "flux": F})
    coef = simulate(df, sampling=LAM, save_file=False, disable_info=True)
    coef = coef[0] if isinstance(coef, tuple) else coef
    con, sam = convert(coef, release="dr4", save_file=False, disable_info=True)
    bp = np.stack(con[con.xp == "BP"].sort_values("source_id").flux.values) / unit
    rp = np.stack(con[con.xp == "RP"].sort_values("source_id").flux.values) / unit
    np.savez(RESP, lam=LAM, u=np.asarray(sam), bp=bp, rp=rp)
    print("response matrix", bp.shape, rp.shape, "->", RESP)


@lru_cache(maxsize=1)
def response():
    z = np.load(RESP)
    return z["u"], z["bp"], z["rp"]


def forward(F):
    """F_lambda on LAM [W m^-2 nm^-1] -> (u, n_bp(u), n_rp(u)) internally calibrated sampled spectra."""
    u, bp, rp = response()
    return u, np.asarray(F) @ bp, np.asarray(F) @ rp


def on_grid(F, grid):
    """Forward-modelled spectrum on the epoch-analysis grids (dict with 'bp', 'rp' pseudo-wavelengths)."""
    u, b, r = forward(F)
    return np.r_[np.interp(grid["bp"], u, b), np.interp(grid["rp"], u, r)]


# --------------------------------------------------------------------------- extinction, passband
def ccm_odonnell(lam_nm, rv=3.1):
    """A(lambda)/E(B-V) for CCM89 with the O'Donnell (1994) optical coefficients."""
    x = 1e3 / np.asarray(lam_nm, float)           # inverse microns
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
    a[uv] = 1.752 - 0.316 * x[uv] - 0.104 / ((x[uv] - 4.67) ** 2 + 0.341)
    b[uv] = -3.090 + 1.825 * x[uv] + 1.206 / ((x[uv] - 4.62) ** 2 + 0.263)
    return rv * (a + b / rv)


@lru_cache(maxsize=1)
def g_passband():
    """Gaia DR4 official G passband (v3.5, ESA/Gaia DPAC, Montegriffo et al. 2026; data/passbands), photon
    transmissivity on LAM. Falls back to g_passband_approx() if the file is missing."""
    f = HERE / "data/passbands/ExtPhotSystemDR4_v3.5.txt"
    if not f.exists():
        return g_passband_approx()
    d = np.loadtxt(f)
    return np.interp(LAM, d[:, 0], np.clip(d[:, 1], 0, None), left=0, right=0)


def g_passband_approx():
    """Approximate G passband (photon response) on LAM: sum of the DR4 BP and RP instrument responses, times a
    smooth tilt exp(b1 x + b2 x^2), x = ln(lambda/600 nm), fitted so that the catalogue G flux / synthetic G flux is
    the same for 12 stars with BP-RP 0.05-3.0 near T CrB (rms 2%; data/xpcal/g_passband_tilt.npy).
    Interim until the official Gaia G passband is used."""
    s = np.zeros_like(LAM)
    for f in ("bp_dr4_v461z-q15", "rp_dr4_v198u-q18"):
        R = np.load(GX + f + "_response.npz")["data"]
        s += np.clip(np.interp(LAM, R[0], R[1], left=0, right=0), 0, None)
    tilt = HERE / "data/xpcal/g_passband_tilt.npy"
    if tilt.exists():
        b1, b2 = np.load(tilt)
        x = np.log(LAM / 600.0)
        s = s * np.exp(b1 * x + b2 * x ** 2)
    return s


def g_flux(F):
    """G-band photon-weighted flux of F_lambda (arbitrary but consistent units)."""
    return float(np.sum(np.asarray(F) * LAM * g_passband()))


# --------------------------------------------------------------------------- hot-component spectra
def planck(T, lam=LAM):
    l = lam * 1e-9
    return 2 * H * C ** 2 / l ** 5 / np.expm1(H * C / (l * KB * T)) * 1e-9


def disc(T_out, T_star=6.0e5, lam=LAM, n=1500):
    """Optically thick steady-state disc, F_lambda (shape only, arbitrary units, face-on):
    T(x) = T_star x^-3/4 (1 - x^-1/2)^1/4, x = r/R_in, integrated from x = 1 to the radius where T = T_out.
    T_star = (3 G M Mdot / 8 pi sigma R_in^3)^1/4 ~ 6e5 K for M = 1.3 Msun, Mdot = 6e-8 Msun/yr, R_in = R_WD."""
    xs = np.logspace(np.log10(1.0001), 8, 20000)
    Tx = T_star * xs ** -0.75 * (1 - xs ** -0.5) ** 0.25
    xo = xs[np.argmax(Tx)] if T_out >= Tx.max() else xs[np.where((Tx < T_out) & (xs > xs[np.argmax(Tx)]))[0][0]]
    x = np.logspace(np.log10(1.0001), np.log10(xo), n)
    T = T_star * x ** -0.75 * (1 - x ** -0.5) ** 0.25
    w = x * np.gradient(x)                        # 2 pi r dr in units of R_in^2 (constant 2 pi dropped)
    return (planck(T[:, None], lam[None, :]) * w[:, None]).sum(0)


def nebular_h(Te=1.0e4, lam=LAM, nmax=40):
    """Hydrogen free-bound + free-free continuum, F_lambda (hydrogenic, Gaunt factors 1), arbitrary units."""
    nu = C / (lam * 1e-9)
    chi = 13.598 * 1.602176634e-19
    kT = KB * Te
    s = np.ones_like(nu)                                   # free-free term
    for n in range(1, nmax + 1):
        edge = chi / n ** 2
        s += np.where(H * nu >= edge, 2 * chi / (kT * n ** 3) * np.exp(edge / kT), 0.0)
    jnu = Te ** -0.5 * np.exp(-H * nu / kT) * s
    return jnu * C / (lam * 1e-9) ** 2


LINES = {   # vacuum wavelengths [nm]; groups with fixed internal ratios
    "Halpha": {656.46: 1.0},
    "Balmer": {486.27: 1.0, 434.17: 0.468, 410.29: 0.259, 397.12: 0.159, 389.02: 0.105},   # Case B rel. to Hbeta
    "HeI": {587.73: 1.0, 667.99: 0.28, 706.72: 0.30, 501.71: 0.22, 447.27: 0.45},
    "HeII": {468.71: 1.0},
    "OI": {844.88: 1.0, 777.54: 0.5},
    "Paschen": {1005.2: 0.09, 955.0: 0.12, 923.2: 0.13, 901.8: 0.15, 886.5: 0.17, 875.0: 0.19, 866.5: 0.21},
}


def line_group(name, sigma=0.4, lam=LAM):
    f = np.zeros_like(lam)
    for wl, w in LINES[name].items():
        g = np.exp(-0.5 * ((lam - wl) / sigma) ** 2)
        f += w * g / g.sum()
    return f


def test():
    """Round trip: GaiaXPy-calibrated mean SED of T CrB -> forward model, against its internal mean spectrum."""
    import pickle
    d = HERE / "data/xpcal"
    cal = pd.read_pickle(d / "tcrb_cal.pkl")
    con = pd.read_pickle(d / "tcrb_con.pkl")
    sam = np.asarray(pickle.load(open(d / "tcrb_con_sampling.pkl", "rb")))
    F = np.interp(LAM, np.arange(336, 1021, 1.0), np.asarray(cal.flux.iloc[0]), left=0, right=0)
    u, b, r = forward(F)
    for band, n in (("BP", b), ("RP", r)):
        true = np.interp(u, sam, np.asarray(con[con.xp == band].flux.iloc[0]))
        m = (u > 8) & (u < 52)
        ratio = n[m] / true[m]
        print(f"{band}: forward/internal median {np.median(ratio):.3f}, 5-95% {np.percentile(ratio, [5, 95]).round(3)}")


if __name__ == "__main__":
    {"build": build, "test": test}[sys.argv[1]]()
