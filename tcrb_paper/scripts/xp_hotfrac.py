"""Hot-component fraction of T CrB's G-band light, transit by transit, from Gaia DR4 epoch XP spectra.

Every epoch spectrum (BP and RP, internally sampled, pseudo-wavelength in samples) is interpolated onto a
common pseudo-wavelength grid and divided by the G flux of the same transit (EpochPhotometry). Templates are
the median of such G-normalised epoch spectra of comparison stars near T CrB (same scanning law, similar
brightness, see fetch_templates.py). T CrB's epoch k is then fitted as a non-negative combination

    y_k = sum_j c_kj Giant_j + sum_m d_km Hot_m

so c and d are G-band flux fractions directly: f_hot,k = sum d / (sum c + sum d), and sum c + sum d = 1 is a
closure test. Pass 1 fits every epoch with all templates; pass 2 fixes the giant to the median mixture of
pass 1 (the giant's spectrum does not change), leaving one giant scale + the hot templates per epoch.

    python tcrb_paper/scripts/xp_hotfrac.py [--floor 0.02] [--hot A|A+Ha] [--tag NAME]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

HERE = Path(__file__).resolve().parents[1]
TCRB = 1220110705972528512
GIANTS = [1317188786611600896, 1303065868991275776, 1315387271169357568, 1317105704764463488,
          1317250771579699456, 1220138880957883520, 1218995148346916480, 1206360557153028352, 1316438404285753600]
HOT = [1218376741774892288, 1320100430841116672]
GRID = {"bp": np.arange(6.0, 54.0, 1.0), "rp": np.arange(6.0, 51.0, 1.0)}
JD0 = 2455197.5


def _w860():
    """RP pixels of GRID with 850 < lambda < 870 nm (DR4 dispersion relation)."""
    D = np.load("/home/christian/miniforge3/lib/python3.12/site-packages/gaiaxpy/config/calibrator_config/dr4/basic/"
                "rp_dr4_v198u-q18_dispersion.npz")["data"]
    o = np.argsort(D[1])
    lam = np.interp(GRID["rp"], D[1][o], D[0][o])
    return np.r_[np.zeros(len(GRID["bp"]), bool), (lam > 850) & (lam < 870)]


W860 = _w860()


def regrid(df: pd.DataFrame, gflux: dict) -> pd.DataFrame:
    """One row per transit: G-normalised flux and error on the common grid (BP then RP), or dropped."""
    rows = []
    for _, r in df.iterrows():
        g = gflux.get(int(r.transit_id))
        if g is None or not np.isfinite(g) or g <= 0:
            continue
        parts, errs = [], []
        ok = True
        for b in ("bp", "rp"):
            w, f, e = r[f"{b}_pseudo_wavelength"], r[f"{b}_flux"], r[f"{b}_flux_error"]
            m = r[f"{b}_masked_samples"]
            if w is None or f is None or len(f) < 50 or (m is not None and len(m) > 0):
                ok = False
                break
            w, f, e = np.asarray(w, float), np.asarray(f, float), np.asarray(e, float)
            if w[0] > GRID[b][0] or w[-1] < GRID[b][-1] or not np.all(np.isfinite(f)):
                ok = False
                break
            parts.append(np.interp(GRID[b], w, f) / g)
            errs.append(np.interp(GRID[b], w, e) / g)
        if ok:
            rows.append({"source_id": int(r.source_id), "transit_id": int(r.transit_id),
                         "jd": JD0 + float(r.bp_obs_time), "y": np.concatenate(parts), "e": np.concatenate(errs),
                         "gflux": g, "bp_gate": int(r.bp_gate), "rp_gate": int(r.rp_gate),
                         "window_class": int(r.window_class)})
    out = pd.DataFrame(rows)
    if len(out) > 10:
        # transits whose G flux disagrees with their own XP flux (failed epoch photometry, e.g. G off by 2 mag)
        lr = np.log10([np.sum(y) for y in out.y])
        mad = 1.4826 * np.median(np.abs(lr - np.median(lr)))
        out = out[np.abs(lr - np.median(lr)) < 5 * max(mad, 0.005)].reset_index(drop=True)
    return out


def gflux_map(ph: pd.DataFrame, sid: int) -> dict:
    p = ph[ph.source_id == sid]
    return dict(zip(p.transit_id.astype(int), p.g_flux.astype(float)))


def template(reg: pd.DataFrame, sid: int):
    Y = np.stack(reg[reg.source_id == sid].y.values)
    med = np.median(Y, 0)
    mad = 1.4826 * np.median(np.abs(Y - med), 0) / np.sqrt(len(Y))
    return med, mad, len(Y), np.median(np.abs(Y - med), 0) / np.abs(med)


def fit(y, sig, T):
    A = T / sig[:, None]
    c, _ = nnls(A, y / sig)
    r = (y - T @ c) / sig
    return c, float(r @ r)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--floor", type=float, default=0.02, help="fractional per-sample error floor")
    ap.add_argument("--giants", default="all", help="comma-separated source_ids, or 'all'")
    ap.add_argument("--hot", default="A", help="A: the two A-star templates; A+line: plus a free emission line at H-alpha")
    ap.add_argument("--tag", default="baseline")
    a = ap.parse_args()
    D = HERE / "data"
    xp_t = pd.read_parquet(D / "templates/xp_epoch.parquet")
    xp_c = pd.read_parquet(D / "XpEpochSpectrumGoldenSample.parquet")
    ph = pd.read_parquet(D / "templates/epoch_photometry.parquet")
    giants = GIANTS if a.giants == "all" else [int(s) for s in a.giants.split(",")]

    reg = pd.concat([regrid(xp_t[xp_t.source_id == s], gflux_map(ph, s)) for s in giants + HOT], ignore_index=True)
    tc = regrid(xp_c, gflux_map(ph, TCRB))
    tpl = {s: template(reg, s) for s in giants + HOT}
    print("templates (n epochs, median per-epoch scatter of normalised flux):")
    for s, (m, e, n, sc) in tpl.items():
        print(f"  {s} {'giant' if s in giants else 'hot  '} n={n:3d}  scatter {np.median(sc):.3f}")
    Tg = np.column_stack([tpl[s][0] for s in giants])
    Th = np.column_stack([tpl[s][0] for s in HOT])
    nb = len(GRID["bp"])
    extra = []
    if a.hot == "A+line":
        # H-alpha: locate from the A-star templates' absorption dip in RP, model as a Gaussian of the local LSF
        rp = Th[nb:, 0] / np.median(Th[nb:, 0])
        cont = pd.Series(rp).rolling(7, center=True, min_periods=1).median().values
        k = int(np.argmin(rp[5:-5] / cont[5:-5])) + 5
        x = np.arange(len(rp))
        line = np.zeros(len(Tg))
        line[nb:] = np.exp(-0.5 * ((x - k) / 1.2) ** 2)
        extra = [line / line.sum() * 0.02]
        print(f"  H-alpha placed at RP sample {GRID['rp'][k]:.0f}")
    T = np.column_stack([Tg, Th, *extra])
    ng, nh = Tg.shape[1], Th.shape[1] + len(extra)

    out = []
    for _, r in tc.iterrows():
        sig = np.sqrt(r.e ** 2 + (a.floor * np.abs(r.y)) ** 2)
        c, chi2 = fit(r.y, sig, T)
        out.append({"transit_id": r.transit_id, "jd": r.jd, "c": c, "chi2_1": chi2})
    C1 = np.stack([o["c"] for o in out])
    mix = np.median(C1[:, :ng] / np.maximum(C1[:, :ng].sum(1, keepdims=True), 1e-9), 0)
    mix /= mix.sum()
    G = Tg @ mix                                                   # giant spectrum per unit G flux
    T2 = np.column_stack([G, Th, *extra])
    rows = []
    resid = []
    for (_, r), o in zip(tc.iterrows(), out):
        sig = np.sqrt(r.e ** 2 + (a.floor * np.abs(r.y)) ** 2)
        c, chi2 = fit(r.y, sig, T2)
        # flux of the line component counts as hot light; the template components are already in G units
        hot_g = c[1:1 + Th.shape[1]].sum() + (c[-1] * 0.0 if extra else 0.0)
        tot = c[0] + hot_g
        f1 = o["c"][ng:ng + Th.shape[1]].sum() / max(o["c"][:ng].sum() + o["c"][ng:ng + Th.shape[1]].sum(), 1e-9)
        rows.append({"transit_id": r.transit_id, "jd": r.jd, "giant": c[0], "hot": hot_g, "closure": tot,
                     "f_hot": hot_g / tot if tot > 0 else np.nan, "f_hot_pass1": f1, "chi2": chi2,
                     "chi2_1": o["chi2_1"], "n_pix": len(r.y), "gflux": r.gflux, "line": c[-1] if extra else 0.0,
                     "bp_gate": r.bp_gate, "rp_gate": r.rp_gate, "window_class": r.window_class})
        resid.append((r.y - T2 @ c) / r.y)
        rows[-1]["f_860"] = float((T2[W860, 1:] @ c[1:]).sum() / (T2[W860] @ c).sum())
        rows[-1]["unmodelled"] = float(np.sum(r.y - T2 @ c) / np.sum(r.y))     # photon-weighted, BP+RP
    res = pd.DataFrame(rows).sort_values("jd")
    res["year"] = 2000 + (res.jd - 2451544.5) / 365.25
    res["G"] = -2.5 * np.log10(res.gflux) + 25.6874          # DR3/DR4 G zero point (approximate, for display)
    out_dir = HERE / "results"
    res.to_csv(out_dir / f"xp_hotfrac_{a.tag}.csv", index=False)
    R = np.stack(resid)
    np.save(out_dir / f"xp_resid_{a.tag}.npy", R)
    q = lambda v: np.percentile(v, [16, 50, 84]).round(4).tolist()
    summ = {"tag": a.tag, "n_epochs": int(len(res)), "floor": a.floor, "hot": a.hot, "giants": [str(s) for s in giants],
            "giant_mix": dict(zip(map(str, giants), mix.round(3).tolist())),
            "f_hot_pc": q(res.f_hot), "f_hot_mean": float(res.f_hot.mean()),
            "f_hot_flux_weighted": float((res.hot * res.gflux).sum() / (res.closure * res.gflux).sum()),
            "closure_pc": q(res.closure), "unmodelled_pc": q(res.unmodelled), "chi2_per_pix_median": float(np.median(res.chi2 / res.n_pix)),
            "f_hot_by_year": res.groupby(res.year.astype(int)).f_hot.agg(["count", "median", "std"]).round(4).to_dict("index"),
            "resid_rms_by_pixel_pct": (100 * np.sqrt(np.mean(R ** 2, 0))).round(2).tolist()}
    (out_dir / f"xp_hotfrac_{a.tag}.json").write_text(json.dumps(summ, indent=1, default=str))
    print("giant mixture:", summ["giant_mix"])
    print(f"epochs {len(res)}; f_hot 16/50/84% {summ['f_hot_pc']}; flux-weighted {summ['f_hot_flux_weighted']:.4f}; "
          f"pass-1 median {res.f_hot_pass1.median():.4f}")
    print(f"closure (giant+hot in G units) 16/50/84% {summ['closure_pc']}; chi2/pix median {summ['chi2_per_pix_median']:.2f}")
    print(f"unmodelled XP flux fraction 16/50/84% {summ['unmodelled_pc']}")
    print("by year:", json.dumps(summ["f_hot_by_year"]))
    print("residual rms by sample [%] BP:", np.round(100 * np.sqrt(np.mean(R[:, :nb] ** 2, 0)), 1).tolist())
    print("                         RP:", np.round(100 * np.sqrt(np.mean(R[:, nb:] ** 2, 0)), 1).tolist())
    print("median residual [%] BP:", np.round(100 * np.median(R[:, :nb], 0), 1).tolist())
    print("                    RP:", np.round(100 * np.median(R[:, nb:], 0), 1).tolist())


if __name__ == "__main__":
    main()
