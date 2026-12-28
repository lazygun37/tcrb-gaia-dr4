"""How far is the light centre of T CrB's Roche-lobe-filling giant from its centre of mass? (28 Dec 2026, revision)

The orbit model assumes that the giant's own light is centred on its centre of mass. A Roche-filling giant is elongated
towards the WD (L1) and gravity-darkened there, so its G-band light centre is displaced along the line joining the
stars, by an amount that depends on the viewing angle, i.e. on orbital phase. Here we
  1. compute the displacement from the Roche surface (giant_radius.surface) at our i and Omega;
  2. subtract it (times the giant's G-band light fraction) from every transit's abscissa and refit the orbit with the
     fast linear model (drift_tests.fit), to see how i, alpha and the size-based lambda change.
Irradiation by the hot component is not modelled (it would move the light centre towards the WD).

    PYTHONPATH=. python tcrb_paper/scripts/giant_photocentre.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import drift_tests as DT  # noqa: E402
import giant_radius as GR  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
WAV_G = 0.75e-6                       # flux-weighted wavelength of an M3 giant in the G band [m]


def displacement(s, phase, i, Om, u_ld):
    """Flux-weighted centroid (north, east) of the visible giant, in units of the separation a."""
    xy, f = GR.project(s, phase, i, Om, WAV_G, u_ld)
    return f @ xy / f.sum()


def main():
    ds = json.loads((HERE / f"results/derived_summary_{GR.TAG}.json").read_text())
    i, Om = ds["i_deg"][0], ds["Omega_deg"][0]
    aRG, plx, fh = ds["a_giant_AU"][0], ds["plx_mas"][0], ds["fhot_mean_astrometric_transits"]
    tr = DT.load_tcrb()
    w = tr.w.values - tr.xp_shift.values                 # abscissae with the fixed chromatic shift removed
    base = DT.fit(tr, w, DT.DRIFT)
    out = {"baseline_fast_fit": {k: base[k] for k in ("alpha", "i", "Omega", "floor", "chi2")}}
    ph = ((tr.jd.values - GR.T_FRONT) / GR.P) % 1
    grid = np.arange(0, 1, 1 / 48)
    for q, beta, u in ((0.62, 0.08, 0.6), (0.62, 0.25, 0.6), (0.62, 0.08, 0.8), (0.78, 0.08, 0.6)):
        s = GR.surface(q, beta=beta)
        disp = np.array([displacement(s, p, i, Om, u) for p in grid])
        # component along the projected line from the giant to the WD, relative to that line's projected length
        B = np.array([GR.sky_frame(p, i, Om)[0, :2] for p in grid])
        along = np.sum(disp * B, axis=1) / np.sum(B ** 2, axis=1)
        amas = aRG * plx * (1 + q)                       # angular size of the separation a [mas]
        dN, dE = (np.interp(ph, np.r_[grid, 1], np.r_[disp[:, k], disp[0, k]]) for k in (0, 1))
        dw = (1 - fh) * amas * (dE * np.sin(tr.psi.values) + dN * np.cos(tr.psi.values))
        f = DT.fit(tr, w - dw, DT.DRIFT)
        # size-based lambda with the corrected alpha (same formula as derived.py)
        lam = lambda a: (aRG - a / plx) / (fh * aRG)  # noqa: E731
        out[f"q{q}_beta{beta}_u{u}"] = dict(
            displacement_AU_mean=float(np.mean(along) * aRG * (1 + q)), displacement_AU_min=float(along.min() * aRG * (1 + q)),
            displacement_AU_max=float(along.max() * aRG * (1 + q)), rms_dw_mas=float(dw.std()),
            delta_i=f["i"] - base["i"], delta_alpha=f["alpha"] - base["alpha"], delta_Omega=f["Omega"] - base["Omega"],
            delta_chi2=f["chi2"] - base["chi2"], delta_lambda_size=lam(ds["alpha_mas"][0] + f["alpha"] - base["alpha"]) - ds["lambda_size"][0])
    print(json.dumps(out, indent=1))
    (HERE / "results/giant_photocentre.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
