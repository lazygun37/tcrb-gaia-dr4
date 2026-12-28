"""Component masses of T CrB from the CHARA angular diameter of the giant and the Gaia orbit (28 Dec 2026, revision).

Idea. The Gaia + RV orbit gives the giant's orbit a_RG [AU] and the parallax, and f(m)/sin^3 i ties M_WD to M_RG, but
one more constraint is needed for the individual masses. If the giant fills its Roche lobe, its angular size is
    theta_vol = 2 (R_L/a)(q) (1 + q) a_RG varpi          (q = M_RG / M_WD, a = (1 + q) a_RG),
which rises steeply with q. Norris et al. (2026, ApJL 1004, L13) measured limb-darkened-disc diameters with CHARA.

A Roche-filling star is not a sphere, so a fitted disc diameter depends on the orbital phase, on the inclination and on
the orientation of the orbit on the sky relative to the baselines. Norris et al. did not know the orientation; the Gaia
orbit measures it (Omega). For each of their epochs we therefore
  1. build the Roche surface (synchronous, gravity darkening T ~ g^0.08, linear limb darkening as in Norris et al.),
  2. project it on the sky with our i, Omega and orbital phase,
  3. compute V^2 on the CHARA baselines used, and fit it exactly as they did: limb-darkened disc + free V0^2,
giving the ratio c = theta_fit / theta_vol. The measured diameter divided by c is then compared with theta_vol(q).

Assumptions: the giant fills its Roche lobe (an under-filling giant would need a larger q, so M_RG is then a lower
limit); hour angles are not published, so c is averaged over HA = -2..+2 h and its scatter is kept as an error.

Outputs: results/giant_radius.json, results/giant_radius_epochs.csv.

    PYTHONPATH=. python tcrb_paper/scripts/giant_radius.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq, least_squares
from scipy.special import j1
from scipy.special import jv
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).parent))
import roche_ellipsoidal as R  # noqa: E402
from derived import PLX_BIAS_Z  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
TAG = "xpfix_badrift5_fdxp_q"
P = 227.5494                          # orbital period [d]
T_FRONT = 2455370.61                  # conjunction with the giant in front (Table 1) [BJD]
DEC = np.radians(25.920)              # T CrB declination
LAT = np.radians(34.2244)             # CHARA latitude
MAS = np.pi / 180 / 3600e3            # rad per mas
RSUN_AU = 1 / 215.032

# CHARA telescope positions (east, north) in metres relative to S1 (ten Brummelaar et al. 2005); heights neglected
TEL = {"S1": (0.0, 0.0), "S2": (-5.75, 33.58), "E1": (125.33, 305.93), "E2": (70.39, 269.71),
       "W1": (-175.07, 216.32), "W2": (-69.09, 199.34)}

# Norris et al. (2026), Table 2: date, telescopes (from their Figs A1-A2), LDD diameters and errors [mas]
EPOCHS = [("2022-03-03", "E1 E2 S1 W2", 0.71, 0.06, None, None),
          ("2023-05-09", "E1 E2 S1 S2 W2", 0.74, 0.01, 0.81, 0.04),
          ("2023-06-04", "E1 E2 S1 S2 W1 W2", 0.73, 0.04, 0.77, 0.02),
          ("2023-09-09", "E2 S1 S2 W1 W2", 0.72, 0.01, None, None),
          ("2024-06-22", "E1 E2 S1 S2 W1 W2", 0.64, 0.01, 0.66, 0.01),
          ("2024-06-23", "E1 E2 S1 S2 W1 W2", 0.68, 0.01, 0.67, 0.02),
          ("2025-02-26", "E1 S1 S2 W2", None, None, 0.67, 0.02)]
BANDS = {"H": (1.65e-6, 0.4827), "K": (2.20e-6, 0.3871)}   # wavelength [m], linear limb-darkening coefficient


def surface(q, nth=80, nph=160, beta=0.08, fill=0.9995):
    """Roche-lobe-filling giant in the body frame (units of the separation a).

    Input: q = M_RG/M_WD; beta = gravity-darkening exponent; fill = linear scale factor (just inside L1).
    Returns positions r (N,3), outward normals n (N,3), areas dA (N,), T/T_eff (N,) and the volume radius r_vol.
    The giant is at the origin and the WD at (1, 0, 0); z is the orbital axis.
    """
    q2 = 1.0 / q
    xl1 = brentq(lambda x: R.grad(x, 0, 0, q2)[0], 1e-3, 1 - 1e-3)
    om = R.omega(xl1, 0, 0, q2)
    th, ph = (np.arange(nth) + 0.5) * np.pi / nth, (np.arange(nph) + 0.5) * 2 * np.pi / nph
    TH, PH = (v.ravel() for v in np.meshgrid(th, ph, indexing="ij"))
    d = np.column_stack([np.sin(TH) * np.cos(PH), np.sin(TH) * np.sin(PH), np.cos(TH)])
    lo, hi = np.full(TH.size, 1e-3), np.full(TH.size, xl1)
    for _ in range(50):                                  # bisection for the radius along each direction
        mid = 0.5 * (lo + hi)
        ins = R.omega(*(mid[:, None] * d).T, q2) > om
        lo, hi = np.where(ins, mid, lo), np.where(ins, hi, mid)
    r = fill * 0.5 * (lo + hi)
    x = r[:, None] * d
    g = np.column_stack(R.grad(*x.T, q2))
    gm = np.linalg.norm(g, axis=1)
    n = -g / gm[:, None]
    dom = np.sin(TH) * (np.pi / nth) * (2 * np.pi / nph)
    dA = r ** 2 * dom / np.clip(np.sum(n * d, axis=1), 1e-3, None)
    T = (gm / np.average(gm, weights=dA)) ** beta
    return x, n, dA, T, (np.sum(r ** 3 * dom) / (4 * np.pi)) ** (1 / 3)


def sky_frame(phase, i, Om):
    """Body axes in sky coordinates (north, east, away from us), as rows of a 3x3 matrix.

    phase = 0 when the giant is in front of the WD; i, Om in degrees (Om: ascending node of the giant, receding).
    """
    i, Om = np.radians(i), np.radians(Om)
    u = 2 * np.pi * phase - np.pi / 2                    # angle from the ascending node; giant nearest at u = -90 deg
    pos = lambda v: np.array([np.cos(Om) * np.cos(v) - np.sin(Om) * np.sin(v) * np.cos(i),  # noqa: E731
                              np.sin(Om) * np.cos(v) + np.cos(Om) * np.sin(v) * np.cos(i), np.sin(v) * np.sin(i)])
    x = -pos(u)                                          # from the giant towards the WD
    y = -pos(u + np.pi / 2)                              # direction of the giant's motion reversed = WD's motion
    return np.array([x, y, np.cross(x, y)])


def project(s, phase, i, Om, wav, u_ld, teff=3560.0):
    """Sky positions (north, east; units of a) and fluxes of the visible surface elements at wavelength wav [m]."""
    x, n, dA, T, _ = s
    B = sky_frame(phase, i, Om)
    X, N = x @ B, n @ B
    mu = -N[:, 2]                                        # observer is at negative 'away'
    v = mu > 0
    I0 = 1 / np.expm1(R.H * R.C / (wav * R.KB * teff * T[v]))
    return X[v, :2], I0 * (1 - u_ld + u_ld * mu[v]) * mu[v] * dA[v]


def uv(tels, ha_h, wav):
    """Spatial frequencies (north, east) [cycles/rad] of all baselines among tels at hour angle ha_h [h]."""
    H = np.radians(15 * ha_h)
    t = tels.split()
    out = []
    for a in range(len(t)):
        for b in range(a + 1, len(t)):
            E, Nn = np.subtract(TEL[t[b]], TEL[t[a]])
            X, Y, Z = -np.sin(LAT) * Nn, E, np.cos(LAT) * Nn       # equatorial baseline components
            uu = np.sin(H) * X + np.cos(H) * Y
            vv = -np.sin(DEC) * np.cos(H) * X + np.sin(DEC) * np.sin(H) * Y + np.cos(DEC) * Z
            out.append((vv / wav, uu / wav))
    return np.array(out)


def v_ldd(theta, rho, u_ld):
    """Visibility amplitude of a linearly limb-darkened disc: diameter theta [mas], spatial frequency rho [1/rad]."""
    z = np.pi * theta * MAS * rho + 1e-9
    a, b = 1 - u_ld, u_ld
    return (a * j1(z) / z + b * np.sqrt(np.pi / 2) * jv(1.5, z) / z ** 1.5) / (a / 2 + b / 3)


def fitted_diameter(s, scale, phase, i, Om, tels, band, ha):
    """Diameter [mas] that a limb-darkened-disc fit (free V0^2, 5 per cent V^2 errors) returns for the Roche star.

    scale = angular size of the separation a [mas]; ha = list of hour angles [h] observed together.
    """
    wav, u_ld = BANDS[band]
    xy, f = project(s, phase, i, Om, wav, u_ld)
    k = np.vstack([uv(tels, h, wav) for h in ha])
    V = np.abs(np.exp(-2j * np.pi * (k @ (xy * scale * MAS).T)) @ f) / f.sum()
    rho, y = np.linalg.norm(k, axis=1), V ** 2
    sig = np.hypot(0.05 * y, 0.002)
    r = least_squares(lambda p: (p[1] * v_ldd(p[0], rho, u_ld) ** 2 - y) / sig, [0.7, 1.0])
    return r.x[0]


def main():
    d = pd.read_parquet(HERE / f"results/derived_{TAG}.parquet")
    varpi, aRG, inc, Om = d.plx_mas.values - PLX_BIAS_Z, d.a_giant_AU.values, d.i_deg.values, d.Omega_deg.values
    F = d.f_over_sin3i.values
    mv, ma, mi, mO = (float(np.median(v)) for v in (varpi, aRG, inc, Om))
    # sanity check of the machinery: a sphere must return its own diameter
    s = surface(0.7)
    sph = (np.random.default_rng(0).normal(size=(40000, 3)))
    sph /= np.linalg.norm(sph, axis=1)[:, None]
    ball = (sph * 0.35, sph, np.ones(len(sph)), np.ones(len(sph)), 0.35)
    chk = fitted_diameter(ball, 1.05, 0.2, mi, mO, "E1 E2 S1 S2 W1 W2", "H", [-1, 1])
    print(f"sphere check: input {2 * 0.35 * 1.05:.4f} mas, fitted {chk:.4f} mas")

    # theta_vol(q) for a unit orbit a_RG * varpi = 1 mas, tabulated with the true Roche volume radius
    qs = np.linspace(0.2, 1.6, 57)
    surf = {float(q): surface(q) for q in qs}
    gq = np.array([2 * surf[float(q)][4] * (1 + q) for q in qs])

    # correction factors c = theta_fit / theta_vol per epoch and band
    HAS = [[-2, -1], [-1, 0], [0, 1], [1, 2], [-1, 1]]
    qc = [0.5, 0.65, 0.8, 1.0]
    rows = []
    for date, tels, h, eh, k, ek in EPOCHS:
        jd = pd.Timestamp(date).to_julian_date() + 0.3
        ph = ((jd - T_FRONT) / P) % 1
        row = dict(date=date, phase=ph, telescopes=tels)
        for band, th, eth in (("H", h, eh), ("K", k, ek)):
            if th is None:
                continue
            c = {}
            for q in qc:
                sq = surf[float(qs[np.argmin(abs(qs - q))])]
                scale = ma * mv * (1 + q)
                vals = [fitted_diameter(sq, scale, ph, mi, mO, tels, band, ha) / (2 * sq[4] * scale) for ha in HAS]
                c[q] = (np.mean(vals), np.std(vals))
            # sensitivity to i and Omega (1 sigma) and, for comparison, the full range if Omega were unknown
            sq = surf[float(qs[np.argmin(abs(qs - 0.65))])]
            scale = ma * mv * 1.65
            ref = 2 * sq[4] * scale
            allpa = [np.mean([fitted_diameter(sq, scale, ph, mi, o, tels, band, ha) for ha in HAS]) / ref
                     for o in np.arange(0, 180, 15)]
            row |= {f"theta_{band}": th, f"err_{band}": eth, f"c_{band}": c[0.65][0], f"c_{band}_ha_rms": c[0.65][1],
                    f"c_{band}_q0.5": c[0.5][0], f"c_{band}_q1.0": c[1.0][0],
                    f"c_{band}_allPA_min": min(allpa), f"c_{band}_allPA_max": max(allpa)}
        rows.append(row)
    e = pd.DataFrame(rows)
    e.to_csv(HERE / "results/giant_radius_epochs.csv", index=False)
    print(e.round(3).to_string())

    # masses. Volume-equivalent diameter from each data selection: mean over epochs of theta/c, with the published
    # epoch-average uncertainty as a common (calibration) error
    rng = np.random.default_rng(5)
    y = pd.to_datetime(e.date).dt.year
    sel = {"H_all": ("H", e.theta_H.notna(), 0.04), "H_2022-23": ("H", e.theta_H.notna() & (y < 2024), 0.04),
           "H_2022-23_formal": ("H", e.theta_H.notna() & (y < 2024), 0.015),
           "K_all": ("K", e.theta_K.notna(), 0.07), "K_2023": ("K", e.theta_K.notna() & (y < 2024), 0.04)}
    out = {"tag": TAG, "aRG_varpi_mas": float(np.median(aRG * varpi)), "sphere_check": [0.735, float(chk)]}
    pc = lambda v: [float(np.median(v)), float(np.percentile(v, 84) - np.median(v)), float(np.median(v) - np.percentile(v, 16))]  # noqa: E731
    for name, (b, m, err) in sel.items():
        t = e[m]
        tv = float((t[f"theta_{b}"] / t[f"c_{b}"]).mean())
        th = rng.normal(tv, err, len(d))
        q = np.interp(th / (aRG * varpi), gq, qs, left=np.nan, right=np.nan)
        ok = np.isfinite(q)
        # f/sin^3 i = M_WD^3/(M_WD + M_RG)^2 = M_WD / (1 + q)^2
        mw = F * (1 + q) ** 2
        mr = q * mw
        Rg = 0.5 * th / varpi / RSUN_AU                    # [mas/mas] = AU -> Rsun
        out[name] = {"theta_raw_mean": float(t[f"theta_{b}"].mean()), "theta_vol_mas": tv, "err_mas": err,
                     "R_vol_Rsun": pc(Rg), "q": pc(q[ok]), "M_WD": pc(mw[ok]), "M_RG": pc(mr[ok]),
                     "P(M_WD>1.35)": float(np.mean(mw[ok] > 1.35)), "P(M_WD>1.44)": float(np.mean(mw[ok] > 1.44)),
                     "corr_MRG_MWD": float(np.corrcoef(mw[ok], mr[ok])[0, 1]), "a_Rsun": pc((aRG * (1 + q))[ok] / RSUN_AU),
                     "lambda_WD": pc(1 + q[ok]), "frac_outside_grid": float(1 - ok.mean()),
                     "vsini_sync_kms": pc(2 * np.pi * Rg * 6.957e5 / (P * 86400) * np.sin(np.radians(inc)))}
        print(f"\n{name}: ", json.dumps({k: (np.round(v, 3).tolist() if not isinstance(v, str) else v) for k, v in out[name].items()}))
    # angular diameter that a Roche-filling giant would have for given M_RG (median orbit), and for M_WD = 1.37
    f0 = float(np.median(F))
    for mr in (0.69, 0.93, 1.01, 1.12):
        mw = brentq(lambda m: m ** 3 / (m + mr) ** 2 - f0, 0.3, 5)
        out[f"theta_vol_for_M_RG_{mr}"] = float(np.interp(mr / mw, qs, gq) * np.median(aRG * varpi))
        print(mr, round(mw, 3), "theta_vol", round(out[f"theta_vol_for_M_RG_{mr}"], 3))
    # posterior probability that the size-based lever arm lambda reaches the WD value, for the interferometric masses
    ds = json.loads((HERE / f"results/derived_summary_{TAG}.json").read_text())
    fh = rng.normal(ds["fhot_adopted"], 0.020, len(d)) / ds["fhot_adopted"] * ds["fhot_mean_astrometric_transits"]
    lam_size = (aRG - d.alpha_mas.values / varpi) / (fh * aRG)
    for name in ("H_all", "K_2023"):
        th = rng.normal(out[name]["theta_vol_mas"], out[name]["err_mas"], len(d))
        lw = 1 + np.interp(th / (aRG * varpi), gq, qs)
        pt = float(np.mean(lam_size >= lw))
        out[name]["P(lambda_size>=lambda_WD)"], out[name]["sigma_lambda_size_below_WD"] = pt, float(norm.isf(pt))
        print(name, "P(lambda_size >= lambda_WD) =", round(pt, 4), "sigma", round(float(norm.isf(pt)), 2))
    # stronger gravity darkening (T ~ g^0.25) as a variant of the correction factors
    s25 = surface(0.65, beta=0.25)
    sc = ma * mv * 1.65
    out["c_H_beta0.25"] = {r_["date"]: float(np.mean([fitted_diameter(s25, sc, r_["phase"], mi, mO, r_["telescopes"], "H", ha)
                                                    for ha in HAS]) / (2 * s25[4] * sc)) for r_ in rows if "theta_H" in r_}
    print("c_H for T ~ g^0.25:", {k: round(v, 3) for k, v in out["c_H_beta0.25"].items()})
    # difference of the volume radius from the Eggleton formula, as a check of the Roche surface
    egg = 0.49 * 0.7 ** (2 / 3) / (0.6 * 0.7 ** (2 / 3) + np.log(1 + 0.7 ** (1 / 3)))
    print("r_vol(q=0.7)", surface(0.7)[4], "Eggleton", egg)
    out["r_vol_q0.7"], out["r_eggleton_q0.7"] = float(surface(0.7)[4]), float(egg)
    (HERE / "results/giant_radius.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
