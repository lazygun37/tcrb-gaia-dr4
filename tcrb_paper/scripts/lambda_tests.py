"""Is T CrB's lever arm lambda ~ 1 an artefact? Robustness tests,
applied to T CrB's adopted model (xpfix_badrift5_fdxp_q: XP chromatic shift, BA5 field-of-view drift, one noise floor
per FoV at the posterior medians, P = 227.5494 d, photocentre ~ 1 - lam f_hot with f_hot from xp_hotfrac_bb_E0.10).
For fixed lambda the astrometric model is linear (5 parameters + BA5 + 4 Thiele-Innes constants); lambda is
profiled on a grid. Results are added to RESULTS.md ("Is lambda ~ 1 an artefact?", 9 Dec 2026).

  real      lambda profile of the real data (MCMC: 0.21 +0.48/-0.60)
  inject    simulated data with a KNOWN lambda (0, 0.5, 1.0, 1.6), T CrB's epochs, scan angles, f_hot, floors
  halves    orbit amplitude (sign free) in the low- and high-f_hot halves, geometry fixed
  flux      brightness-only response, 1 + k (x - <x>), x = <F>/F_k from the transit G magnitudes (no XP, no K):
            k = 1/<x> for lambda = 1 whatever the giant's light fraction f
  inject_eiv  as inject, but the fit uses f_hot + noise (pair-based upper limit): attenuation of the response
  size      lambda from the size, (1 - a_phot/a_giant)/<f_hot>, for the f_hot variants on record, and the f_hot
            that lambda = 1.6 (WD for M_RG = 0.69) would need

    PYTHONPATH=. python tcrb_paper/scripts/lambda_tests.py [real inject halves flux size] -> results/lambda_tests.json
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import chrom_tests as CT  # noqa: E402
import drift_tests as DT  # noqa: E402
from dr4triples.dayzero.epochfit import campbell_to_thiele_innes  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parent
BASE = "xpfix_badrift5_fdxp_q"
LGRID = np.round(np.arange(-1.5, 3.21, 0.02), 3)


def setup():
    tr = DT.load_tcrb()
    js = json.loads((HERE / f"results/joint_{BASE}.json").read_text())
    x = pd.read_csv(ROOT / js["fd_xp"]).sort_values("jd")
    fh = tr[["transit_id"]].merge(x[["transit_id", "f_hot"]], on="transit_id", how="left").f_hot.to_numpy(copy=True)
    miss = ~np.isfinite(fh)
    fh[miss] = np.interp(tr.jd.values[miss], x.jd.values, x.f_hot.values)
    w = tr.w.values - tr.xp_shift.values
    t = tr.jd.values
    sp, cp = np.sin(tr.psi.values), np.cos(tr.psi.values)
    tau = (t - CT.T_ASTROM) / 365.25
    X5 = np.column_stack([sp, cp, tau * sp, tau * cp, tr.pf.values] + DT.drift_cols(tr, DT.DRIFT))
    M = 2 * np.pi * (t - CT.T_REF) / CT.P
    Xo = np.column_stack([np.cos(M) * sp, np.cos(M) * cp, np.sin(M) * sp, np.sin(M) * cp])
    po = js["posterior"]
    floor = np.where(tr.fov.values, po["s_ast1_mas"][0], po["s_ast_mas"][0])
    sig = np.sqrt(tr.sig.values ** 2 + floor ** 2)
    dz = pd.read_csv(ROOT / "output/gaiadr4/dayzero/epoch/T_CrB_transits.csv")[["transit_id", "G"]]
    G = tr[["transit_id"]].merge(dz, on="transit_id", how="left").G.values
    return dict(tr=tr, fh=fh, n_fh_interp=int(miss.sum()), w=w, t=t, X5=X5, Xo=Xo, sig=sig, js=js, G=G)


def chi2_at(S, w, scale, mask=None):
    m = np.ones(len(w), bool) if mask is None else mask
    X = np.column_stack([S["X5"], S["Xo"] * scale[:, None]])[m] / S["sig"][m, None]
    c, *_ = np.linalg.lstsq(X, w[m] / S["sig"][m], rcond=None)
    r = w[m] / S["sig"][m] - X @ c
    return float(r @ r), c


def profile(S, w):
    fh = S["fh"]
    ch = np.array([chi2_at(S, w, (1 - l * fh) / (1 - l * fh.mean()))[0] for l in LGRID])
    j = int(np.argmin(ch))
    ok = ch < ch[j] + 1
    return float(LGRID[j]), float(LGRID[ok].min()), float(LGRID[ok].max()), ch


def real(S):
    lb, lo, hi, ch = profile(S, S["w"])
    out = {"lambda_best": lb, "lambda_1sigma": [lo, hi], "dchi2_at_1.6": float(ch[np.argmin(abs(LGRID - 1.6))] - ch.min()),
           "dchi2_at_0": float(ch[np.argmin(abs(LGRID))] - ch.min()), "dchi2_at_1": float(ch[np.argmin(abs(LGRID - 1))] - ch.min()),
           "f_hot_mean": float(S["fh"].mean()), "f_hot_rms": float(S["fh"].std()), "n_f_hot_interpolated": S["n_fh_interp"]}
    print("real:", out)
    return out


def truth(S):
    bf = S["js"]["best_fit"]
    A, B, F, G = campbell_to_thiele_innes(bf["alpha"], np.degrees(np.arccos(bf["cosi"])), bf["Omega"], bf["omega"])
    return np.array([B, A, G, F])


def inject(S, nreal=300, seed=11):
    ti = truth(S)
    base = S["X5"] @ chi2_at(S, S["w"], np.ones(len(S["w"])))[1][:S["X5"].shape[1]]
    rng = np.random.default_rng(seed)
    out = {}
    fh = S["fh"]
    for lt in (0.0, 0.5, 1.0, 1.6):
        model = base + (1 - lt * fh) / (1 - lt * fh.mean()) * (S["Xo"] @ ti)
        rec = np.array([profile(S, model + rng.normal(0, S["sig"]))[0] for _ in range(nreal)])
        out[str(lt)] = {"median": float(np.median(rec)), "pc16_84": np.percentile(rec, [16, 84]).tolist()}
        print(f"inject lambda={lt}: recovered median {np.median(rec):.2f} [{np.percentile(rec, 16):.2f}, {np.percentile(rec, 84):.2f}]")
    return out


def halves(S):
    bf = S["js"]["best_fit"]
    A_, B_, F_, G_ = campbell_to_thiele_innes(1.0, np.degrees(np.arccos(bf["cosi"])), bf["Omega"], bf["omega"])
    u = S["Xo"] @ np.array([B_, A_, G_, F_])
    fh = S["fh"]
    hi = fh > np.median(fh)
    X = np.column_stack([S["X5"], u * ~hi, u * hi]) / S["sig"][:, None]
    c, *_ = np.linalg.lstsq(X, S["w"] / S["sig"], rcond=None)
    cov = np.linalg.inv(X.T @ X)
    k = S["X5"].shape[1]
    out = {"f_hot_low": float(fh[~hi].mean()), "f_hot_high": float(fh[hi].mean()),
           "alpha_low": [float(c[k]), float(np.sqrt(cov[k, k]))], "alpha_high": [float(c[k + 1]), float(np.sqrt(cov[k + 1, k + 1]))]}
    r = c[k + 1] / c[k]
    out["ratio_high_low"] = float(r)
    out["ratio_err"] = float(abs(r) * np.hypot(np.sqrt(cov[k, k]) / c[k], np.sqrt(cov[k + 1, k + 1]) / c[k + 1]))
    for lam in (0.0, 1.0, 1.6):
        out[f"pred_lam{lam}"] = float((1 - lam * out["f_hot_high"]) / (1 - lam * out["f_hot_low"]))
    print("halves:", out)
    return out


def flux(S):
    G = S["G"]
    ok = np.isfinite(G)
    F = 10 ** (-0.4 * (G - np.nanmean(G)))
    x = np.where(ok, np.nanmean(F) / np.where(ok, F, 1), np.nan)
    xm = np.nanmean(x)
    kg = np.round(np.arange(-3, 5.01, 0.02), 3)
    ch = np.array([chi2_at(S, S["w"], 1 + k * (np.nan_to_num(x, nan=xm) - xm), ok)[0] for k in kg])
    j = int(np.argmin(ch))
    lo, hi = kg[ch < ch[j] + 1].min(), kg[ch < ch[j] + 1].max()
    out = {"n": int(ok.sum()), "x_mean": float(xm), "x_rms": float(np.nanstd(x)), "G_range": [float(np.nanmin(G)), float(np.nanmax(G))],
           "k_best": float(kg[j]), "k_1sigma": [float(lo), float(hi)], "k_for_lambda1": float(1 / xm),
           "dchi2_at_k0": float(ch[np.argmin(abs(kg))] - ch.min()), "dchi2_at_k_lambda1": float(ch[np.argmin(abs(kg - 1 / xm))] - ch.min())}
    # lambda for the giant's G fraction f = 1 - <f_hot>: lam = k / (f + k - k f <x>)
    f = 1 - S["fh"].mean()
    out["lambda_from_k_best_and_1sigma"] = [float(v / (f + v - v * f * xm)) for v in (kg[j], lo, hi)]
    out["k_for_lambda1.6"] = float(1.6 * f / (1 - 1.6 + 1.6 * f * xm))
    out["dchi2_at_k_lambda1.6"] = float(ch[np.argmin(abs(kg - out["k_for_lambda1.6"]))] - ch.min()) if abs(out["k_for_lambda1.6"]) < 5 else None
    print("flux:", out)
    return out


def size(S):
    """lambda_size = (1 - a_phot/a_giant)/<f_hot> with the baseline a_phot/a_giant (derived.py, zero-point corrected)."""
    d = json.loads((HERE / f"results/derived_summary_{BASE}.json").read_text())
    ap, ag = d["a_phot_AU"][0], d["a_giant_AU"][0]
    short = 1 - ap / ag
    rows = {}
    for tag in ("bb_E0.10", "bb_E0.08", "bb_E0.12"):
        j = json.loads((HERE / f"results/xp_hotfrac_{tag}.json").read_text())
        rows[tag] = j["f_hot_flux_weighted"]
    rows["physical disc (xp_physfit_phys)"] = json.loads((HERE / "results/xp_physfit_phys.json").read_text())["f_hot_flux_weighted"]
    gs = json.loads((HERE / "results/giant_systematics_bb_E0.10.json").read_text())
    out = {"a_phot_over_a_giant": ap / ag, "shortfall_fraction": short, "a_phot_raw_plx_over_a_giant": None,
           "lambda_size_by_fhot": {k: [v, short / v] for k, v in rows.items()},
           "giant_systematics_keys": list(gs.keys())[:12]}
    for lam in (1.0, 1.6, 1.72):
        out[f"f_hot_needed_for_lambda{lam}"] = short / lam
    # without the parallax zero point
    plx_raw = d["plx_mas_raw"][0] if isinstance(d["plx_mas_raw"], list) else d["plx_mas_raw"]
    ap_raw = d["alpha_mas"][0] / plx_raw
    out["shortfall_fraction_no_zeropoint"] = 1 - ap_raw / ag
    out["lambda_size_no_zeropoint"] = (1 - ap_raw / ag) / d["fhot_adopted"]
    print("size:", json.dumps(out, indent=1))
    return out



def fhot_noise(S, dt=0.5):
    """Upper limit on the per-transit f_hot noise: rms difference of XP f_hot between transits < dt days apart
    (includes real flickering), divided by sqrt(2)."""
    x = pd.read_csv(ROOT / S["js"]["fd_xp"]).sort_values("jd")
    d = np.diff(x.f_hot.values)[np.diff(x.jd.values) < dt]
    return float(np.std(d) / np.sqrt(2)), int(len(d))


def inject_eiv(S, nreal=300, seed=12):
    """Errors in variables: the data are simulated with f_hot as 'truth', the fit uses f_hot + Gaussian noise of the
    pair-based amplitude (an upper limit on the measurement noise), as the real fit uses measured f_hot."""
    sf, npair = fhot_noise(S)
    ti = truth(S)
    base = S["X5"] @ chi2_at(S, S["w"], np.ones(len(S["w"])))[1][:S["X5"].shape[1]]
    rng = np.random.default_rng(seed)
    out = {"sigma_f_hot_from_pairs": sf, "n_pairs": npair}
    f0 = S["fh"].copy()
    for lt in (0.0, 1.0, 1.6):
        model = base + (1 - lt * f0) / (1 - lt * f0.mean()) * (S["Xo"] @ ti)
        rec = []
        for _ in range(nreal):
            S["fh"] = f0 + rng.normal(0, sf, len(f0))
            rec.append(profile(S, model + rng.normal(0, S["sig"]))[0])
        S["fh"] = f0
        rec = np.array(rec)
        out[str(lt)] = {"median": float(np.median(rec)), "pc16_84": np.percentile(rec, [16, 84]).tolist(),
                        "frac_below_0.22": float(np.mean(rec <= 0.22))}
        print(f"EIV inject lambda={lt}: recovered median {np.median(rec):.2f} [{np.percentile(rec, 16):.2f}, {np.percentile(rec, 84):.2f}]; "
              f"P(<= 0.22) {np.mean(rec <= 0.22):.3f}")
    return out



if __name__ == "__main__":
    S = setup()
    f = HERE / "results/lambda_tests.json"
    res = json.loads(f.read_text()) if f.exists() else {}
    for w in sys.argv[1:] or ["real", "halves", "flux", "size", "inject"]:
        res[w] = {"real": real, "inject": inject, "inject_eiv": inject_eiv, "halves": halves, "flux": flux, "size": size}[w](S)
        f.write_text(json.dumps(res, indent=1))
