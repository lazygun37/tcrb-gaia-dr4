"""Empirical M-giant template family from nearby, essentially unreddened giants (Gaia DR4 XP mean spectra).

Sample (data/templates/nearby_giants_simbad.csv, from a Gaia DR3 query): luminous giants (M_G < 1) with
parallax > 3 mas (d < 333 pc), |b| > 25 deg, 5.5 < G < 11.5, RUWE < 1.4, XP spectra, BP-RP 2.0-3.5, SIMBAD
spectral type M; Gaia-flagged variables and Miras excluded. At these distances and latitudes E(B-V) is ~0.01-0.03.

For each star: DR4 XpContinuousMeanSpectrum (bulk server) calibrated with GaiaXPy to F_lambda [W m^-2 nm^-1] on
336-1020 nm, extended over xpfwd.LAM (300-1200 nm) by log-linear extrapolation of the end 30 nm, normalised to
unit synthetic G flux. Family: at each wavelength, log F_lambda is fitted as a quadratic in the star's DR4 BP-RP,
which is the template parameter c (intrinsic colour). T_eff labels come from the spectral types (Ridgway et al.
1980 M-giant scale); T_eff(c) is fitted to convert a T_eff prior into a prior on c.

Output: data/templates/giant_family.npz (lam, coef[3, nlam], c_range, teff_coef, rms) and the per-star SEDs.

    PYTHONPATH=. python tcrb_paper/scripts/giant_family.py
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import xpfwd as F  # noqa: E402

from dr4triples.dayzero import cdn  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
D = HERE / "data/templates"
# M-giant effective temperatures by spectral subtype (Ridgway et al. 1980; Belczynski & Mikolajewska 1998 use
# 3560 K for M4 III from this scale)
TEFF_SPT = {0: 3895, 1: 3810, 2: 3730, 3: 3640, 4: 3560, 5: 3420, 6: 3250, 7: 3100}


def teff_from_spt(s):
    m = re.match(r"^M(\d(?:\.\d)?)(?:[-/]M?(\d(?:\.\d)?))?", str(s))
    if not m:
        return np.nan
    a = float(m.group(1))
    b = float(m.group(2)) if m.group(2) else a
    sub = 0.5 * (a + b)
    return float(np.interp(sub, list(TEFF_SPT), list(TEFF_SPT.values())))


def extend(sed):
    """F_lambda on 336-1020 nm -> xpfwd.LAM, log-linear extrapolation from the end 30 nm."""
    lam0 = np.arange(336, 1021, 1.0)
    sed = np.where(np.isfinite(sed), sed, 0.0)
    sed = np.clip(sed, 1e-4 * np.max(sed), None)      # faint, noisy far-blue end of M giants can go <= 0
    out = np.interp(F.LAM, lam0, sed, left=np.nan, right=np.nan)
    for sl, mask in ((slice(0, 30), F.LAM < 336), (slice(-30, None), F.LAM > 1020)):
        p = np.polyfit(lam0[sl], np.log(np.clip(sed[sl], 1e-30, None)), 1)
        out[mask] = np.exp(np.polyval(p, F.LAM[mask]))
    return out


def main():
    from gaiaxpy import calibrate
    s = pd.read_csv(D / "nearby_giants_simbad.csv")
    s = s[s.sp_type.fillna("").str.match(r"^M\d") & (s.phot_variable_flag != "VARIABLE") & (s.otype != "Mi*")
          & (s.bp_rp.between(2.0, 3.5))].reset_index(drop=True)
    ids = [int(x) for x in s.source_id]
    f = D / "nearby_giants_xp_dr4.parquet"
    if not f.exists():
        xp = cdn.read_ranges("Spectroscopy/XpContinuousMeanSpectrum", [(i, i + 1) for i in ids], columns=[])
        gs = cdn.read_ranges("GaiaSource", [(i, i + 1) for i in ids],
                             columns=["source_id", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag"])
        xp.to_parquet(f)
        gs.to_parquet(D / "nearby_giants_gaiasource_dr4.parquet")
    xp = pd.read_parquet(f)
    gs = pd.read_parquet(D / "nearby_giants_gaiasource_dr4.parquet").set_index("source_id")
    cal, _ = calibrate(xp, sampling=np.arange(336, 1021, 1.0), save_file=False)
    rows = []
    for _, r in cal.iterrows():
        sid = int(r.source_id)
        sed = extend(np.asarray(r.flux, float))
        g = gs.loc[sid]
        rows.append(dict(source_id=sid, c=float(g.phot_bp_mean_mag - g.phot_rp_mean_mag), sed=sed / F.g_flux(sed)))
    t = pd.DataFrame(rows).merge(s[["source_id", "main_id", "sp_type"]], on="source_id")
    t["teff_spt"] = t.sp_type.map(teff_from_spt)
    L = np.log(np.stack(t.sed.values))
    c = t.c.values
    coef = np.polyfit(c, L, 2)                     # (3, nlam): log F_lambda = c2 c^2 + c1 c + c0
    model = np.array([np.polyval(coef[:, k], c) for k in range(L.shape[1])]).T
    rms = np.std(L - model, axis=0)
    ok = np.isfinite(t.teff_spt)
    tcoef = np.polyfit(c[ok], t.teff_spt[ok], 1)
    resid_T = t.teff_spt[ok] - np.polyval(tcoef, c[ok])
    np.savez(D / "giant_family.npz", lam=F.LAM, coef=coef, c_range=[c.min(), c.max()], teff_coef=tcoef,
             rms=rms, c=c, teff_spt=t.teff_spt.values, source_id=t.source_id.values, seds=np.exp(L))
    t.drop(columns="sed").to_csv(D / "giant_family_stars.csv", index=False)
    print(f"{len(t)} giants, BP-RP {c.min():.2f}-{c.max():.2f}; log-flux rms about the family: "
          f"median {np.median(rms):.3f}, 400-500 nm {np.median(rms[(F.LAM > 400) & (F.LAM < 500)]):.3f}")
    print(f"T_eff(spT) = {tcoef[0]:.0f} (BP-RP) + {tcoef[1]:.0f}; scatter {np.std(resid_T):.0f} K (n={ok.sum()})")
    for T in (3360, 3460, 3560):
        print(f"  T_eff {T} K -> BP-RP {(T - tcoef[1]) / tcoef[0]:.2f}")
    print(t.sort_values("c")[["main_id", "sp_type", "c", "teff_spt"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
