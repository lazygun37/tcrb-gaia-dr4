"""Merge X-shooter Spectral Library (XSL DR2, ESO Phase 3) arms into one physical spectrum on xpfwd's 1-nm grid.

Inputs: data/xsl/xsl_spectrum_<X>_{uvb,vis,nir}[_nlc].fits from the ESO archive (obs_collection 'XSL'; Gonneau et
al. 2020). Each arm is averaged into 1-nm bins; UVB and NIR are scaled to VIS in the overlaps (540-550 nm and
1000-1015 nm), since the '_nlc' spectra are not corrected for slit losses. Where an arm is missing beyond 1020 nm,
the template is continued with the NIR shape of the other star, scaled at 1000-1015 nm (G and RP have little
weight there). Output: data/xsl/xsl_<X>.npz with lam [nm] and flux [F_lambda, arbitrary units] on xpfwd.LAM.

    python tcrb_paper/scripts/xsl_merge.py
"""
import glob
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).parent))
import xpfwd as F  # noqa: E402

D = Path(__file__).resolve().parents[1] / "data/xsl"
STARS = {"X0332": "C01 Cen (M3/4 III)", "X0335": "nu Vir (M1 III)"}
# Gaia DR3 photometry (G, BP-RP, and G-BP from the catalogue fluxes) used to correct the broad SED shape: the
# '_nlc' spectra come out 0.35-0.45 mag too blue in BP-RP. Both stars are nearby (~90 and ~180 pc), so E(B-V) ~ 0.
GAIA = {"X0332": dict(sid=5372183546686006400), "X0335": dict(sid=3897724469419137664)}
PB = Path(__file__).resolve().parents[1] / "data/passbands"


def synth_mags(flux):
    """Synthetic Gaia G, BP, RP (DR4 v3.5 passbands and Vega zero points) of F_lambda [W m^-2 nm^-1] on F.LAM."""
    d = np.loadtxt(PB / "ExtPhotSystemDR4_v3.5.txt")
    zp = {"G": 25.6273, "BP": 25.3373, "RP": 24.7747}
    out = {}
    for b, c in (("G", 1), ("BP", 3), ("RP", 5)):
        T = np.where(d[:, c] >= 99, 0, d[:, c])
        f = np.interp(d[:, 0], F.LAM, flux, left=0, right=0)
        out[b] = -2.5 * np.log10(0.7278 / (6.62607015e-34 * 2.99792458e8) * np.trapezoid(f * d[:, 0] * 1e-9 * T, d[:, 0])) + zp[b]
    return out


def gaia_mags(sid):
    import io
    import requests
    q = f"SELECT phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag FROM gaiadr3.gaia_source WHERE source_id={sid}"
    r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync",
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=120)
    import pandas as pd
    v = pd.read_csv(io.StringIO(r.text)).iloc[0]
    return {"G": v.phot_g_mean_mag, "BP": v.phot_bp_mean_mag, "RP": v.phot_rp_mean_mag}


def warp_to_gaia(flux, target):
    """Multiply by exp(a + b x), x = ln(lambda/600 nm): a scale and a tilt fitted to Gaia G, BP and RP (least
    squares; a quadratic term is unconstrained by three magnitudes and gives unphysical warps)."""
    from scipy.optimize import least_squares
    x = np.log(F.LAM / 600.0)

    def resid(p):
        m = synth_mags(flux * np.exp(p[0] + p[1] * x))
        return [m[b] - target[b] for b in ("G", "BP", "RP")]
    p = least_squares(resid, [0.0, 0.0]).x
    return flux * np.exp(p[0] + p[1] * x), p


def arm(x, a):
    f = sorted(glob.glob(str(D / f"xsl_spectrum_{x}_{a}*.fits")))
    if not f:
        return None
    d = fits.open(f[0])[1].data
    w, fl = np.asarray(d["WAVE"][0], float), np.asarray(d["FLUX"][0], float)
    ok = np.isfinite(fl) & (fl > 0)
    edges = np.r_[F.LAM - 0.5, F.LAM[-1] + 0.5]
    idx = np.digitize(w[ok], edges) - 1
    out = np.full(len(F.LAM), np.nan)
    for k in np.unique(idx):
        if 0 <= k < len(F.LAM):
            out[k] = np.mean(fl[ok][idx == k])
    return out


def scale(ref, s, lo, hi):
    m = (F.LAM >= lo) & (F.LAM <= hi) & np.isfinite(ref) & np.isfinite(s)
    return np.median(ref[m] / s[m])


def main():
    arms = {x: {a: arm(x, a) for a in ("uvb", "vis", "nir")} for x in STARS}
    nir_any = next(a["nir"] for a in arms.values() if a["nir"] is not None)
    for x, a in arms.items():
        vis = a["vis"]
        uvb = a["uvb"] * scale(vis, a["uvb"], 540, 550)
        nir = a["nir"] if a["nir"] is not None else nir_any
        nir = nir * scale(vis, nir, 1000, 1015)
        flux = np.where(F.LAM < 545, uvb, np.where(F.LAM <= 1010, vis, nir))
        flux = np.where(np.isfinite(flux), flux, np.interp(F.LAM, F.LAM[np.isfinite(flux)], flux[np.isfinite(flux)]))
        flux = flux * 1e-2                                     # erg s^-1 cm^-2 A^-1 -> W m^-2 nm^-1
        m0 = synth_mags(flux)
        tgt = gaia_mags(GAIA[x]["sid"])
        warped, p = warp_to_gaia(flux, tgt)
        m1 = synth_mags(warped)
        np.savez(D / f"xsl_{x}.npz", lam=F.LAM, flux=warped / F.g_flux(warped), flux_raw=flux / F.g_flux(flux),
                 name=STARS[x], nir_borrowed=a["nir"] is None, warp=p)
        print(x, STARS[x], "UVB scale", round(scale(vis, a["uvb"], 540, 550), 3),
              "| BP-RP raw", round(m0["BP"] - m0["RP"], 3), "Gaia", round(tgt["BP"] - tgt["RP"], 3),
              "warped", round(m1["BP"] - m1["RP"], 3), "| warp", np.round(p, 3),
              "| NIR borrowed" if a["nir"] is None else "")


if __name__ == "__main__":
    main()
