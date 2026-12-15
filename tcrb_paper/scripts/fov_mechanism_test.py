"""Can the field-of-view drift be explained by DR4's AGIS calibration applied to a source whose colour or brightness
changed? (Post-freeze, 7 Dec 2026; motivated by Hernandez et al. 2026, arXiv:2612.03167, Sect. 3.4 and App. B.2.)

AGIS applies a large-scale colour correction (Table 3, effect 5) per FoV, CCD, gate and ~62-d time granule, evaluated
at the fixed nu_eff_used; colour_factor_al only describes the ELSF/PSF chromaticity. If T CrB's colour differs from
nu_eff_used, the AGIS term mis-corrects by a(FoV, t) x (nu_true - nu_used), roughly uniform over the CCDs of a
transit. Likewise the magnitude terms (effects 6-8) are evaluated at a fixed G.

Fast linear model (fixed P; orbit, 5 astrometric parameters, one fitted noise floor), XP chromatic shift removed.
Alternatives to the adopted drift (BA5; BA4 until 15 Dec 2026) are compared by chi2 at a common floor (that of the adopted drift).

    PYTHONPATH=. python tcrb_paper/scripts/fov_mechanism_test.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import chrom_tests as CT  # noqa: E402
import drift_tests as D  # noqa: E402
import joint_fit as J  # noqa: E402
from dr4triples.dayzero.epochfit import fit_jitter, thiele_innes_to_campbell, wls  # noqa: E402

HERE = Path(__file__).resolve().parents[1]


def main():
    tr = D.load_tcrb()
    w = tr.w.values - tr.xp_shift.values
    # per-transit G (transit photometry) and XP effective wavenumber on Gaia's scale
    t0, _, _ = J.load(None)
    G = tr[["transit_id"]].merge(t0[["transit_id", "G"]], on="transit_id", how="left").G.to_numpy(float)
    G = np.where(np.isfinite(G), G, np.nanmedian(G))
    xp = pd.read_csv(HERE / "results/nu_eff_xp_bb_E0.10.csv").sort_values("jd")
    nu = tr[["transit_id"]].merge(xp[["transit_id", "nu_xp"]], on="transit_id", how="left").nu_xp.to_numpy(copy=True)
    m = ~np.isfinite(nu)
    nu[m] = np.interp(tr.jd.values[m], xp.jd.values, xp.nu_xp.values)
    dnu = (nu - 0.030) - D.NU_USED                          # nu_true - nu_used [um^-1]
    dG = G - np.median(G)
    tau = (tr.jd.values - CT.T_ASTROM) / 365.25
    P_, F_ = (~tr.fov.values).astype(float), tr.fov.values.astype(float)
    base = CT.design(tr, -1)
    ba4 = D.drift_cols(tr, D.DRIFT)            # the adopted drift (BA5 since 15 Dec 2026)
    models = {
        "offsets only": [P_, F_],
        f"adopted drift ({D.DRIFT.upper()}: offsets + FoV-difference polynomial)": ba4,
        "offsets + per-FoV colour coefficient x (nu_true - nu_used)": [P_, F_, P_ * dnu, F_ * dnu],
        "  ... + coefficients linear in time": [P_, F_, P_ * dnu, F_ * dnu, P_ * dnu * tau, F_ * dnu * tau],
        "offsets + per-FoV magnitude coefficient x (G - <G>)": [P_, F_, P_ * dG, F_ * dG],
        "  ... + coefficients linear in time ": [P_, F_, P_ * dG, F_ * dG, P_ * dG * tau, F_ * dG * tau],
        "offsets + colour and magnitude terms": [P_, F_, P_ * dnu, F_ * dnu, P_ * dG, F_ * dG],
        f"{D.DRIFT.upper()} + per-FoV colour coefficients": ba4 + [P_ * dnu, F_ * dnu],
        f"{D.DRIFT.upper()} + per-FoV magnitude coefficients": ba4 + [P_ * dG, F_ * dG],
    }
    mask = np.ones(len(w), bool)
    Xb = np.column_stack([base] + ba4)
    floor = fit_jitter(Xb, w, tr.sig.values, mask)
    sig = np.sqrt(tr.sig.values ** 2 + floor ** 2)
    out = {"floor_BA4": float(floor), "corr_dnu_dG": float(np.corrcoef(dnu, dG)[0, 1]),
           "corr_dnu_tau": float(np.corrcoef(dnu, tau)[0, 1]), "corr_dG_tau": float(np.corrcoef(dG, tau)[0, 1]),
           "dnu_range": [float(np.percentile(dnu, 5)), float(np.percentile(dnu, 95))],
           "G_range": [float(np.percentile(G, 5)), float(np.percentile(G, 95))], "models": {}}
    print(f"BA4 floor {floor:.3f} mas; corr(dnu, dG) {out['corr_dnu_dG']:+.2f}; corr(dnu, tau) {out['corr_dnu_tau']:+.2f}; "
          f"corr(dG, tau) {out['corr_dG_tau']:+.2f}; nu_true - nu_used 5-95% {out['dnu_range']}; G 5-95% {out['G_range']}")
    for lab, cols in models.items():
        X = np.column_stack([base] + cols)
        c, C, chi2, dof = wls(X, w, sig, mask)
        s_fit = fit_jitter(X, w, tr.sig.values, mask)
        B, A, Gt, F = c[5:9]
        al, inc, *_ = thiele_innes_to_campbell(A, B, F, Gt)
        extra = [[float(c[j] * 1e3), float(np.sqrt(C[j, j]) * 1e3)] for j in range(9, len(c))]
        out["models"][lab] = {"k_extra": len(cols), "chi2_at_BA4_floor": float(chi2), "own_floor": float(s_fit),
                              "i": float(inc), "alpha": float(al), "extra_uas": extra}
        print(f"{lab:58s} k={len(cols):2d}  chi2 {chi2:7.1f}  own floor {s_fit:.3f}  i {inc:5.1f}  "
              + ", ".join(f"{a:+.0f}+-{b:.0f}" for a, b in extra[-4:]))
    (HERE / "results/fov_mechanism_test.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
