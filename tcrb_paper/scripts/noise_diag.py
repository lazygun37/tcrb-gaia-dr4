"""Where does T CrB's 0.15 mas per-transit excess noise come from?  Residuals of the fixed-P joint best fit
against per-transit quantities: within-transit CCD scatter, colour (chromaticity), brightness, gating, time.

    PYTHONPATH=. python tcrb_paper/scripts/noise_diag.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import sys
sys.path.insert(0, str(Path(__file__).parent))
from joint_fit import Model, load, HERE  # noqa: E402

res = json.loads((HERE / "results/joint_gaia_fixP.json").read_text())
tr, rvd, sets = load(None)
m = Model(tr, rvd, 1, fix_P=227.5494)
d = res["best_fit"]
c, cov, *_ = m.lin5(d)
r = m.w - m.orbit_w(d) - m.X5 @ c                       # per-transit residual [mas]

ea = pd.read_parquet(HERE / "data/EpochAstrometryGoldenSample.parquet")
ea = ea.set_index("transit_id")
rows = []
for k, tid in enumerate(tr.transit_id.values):
    if tid not in ea.index:
        rows.append({})
        continue
    e = ea.loc[tid]
    used = np.asarray(e.used_by_agis_al, bool)
    cf = np.asarray(e.colour_factor_al, float)
    gates = np.asarray(e.gates, float)
    rows.append({"cf_al": np.nanmean(cf[used]) if used.any() else np.nan, "nu_eff": float(e.nu_eff_used_in_astrometry),
                 "gate_med": np.nanmedian(gates[used]) if used.any() else np.nan,
                 "n_gate_change": len(set(gates[used])) if used.any() else 0,
                 "ac_rate": float(e.ac_rate), "g_class": int(e.g_class), "zeta": float(e.zeta),
                 "acq_flags": int(e.transit_acq_flags), "proc_flags": int(e.transit_proc_flags)})
X = pd.concat([tr.reset_index(drop=True), pd.DataFrame(rows)], axis=1)
X["res"] = r
X["z"] = r / np.sqrt(tr.sig ** 2 + np.exp(2 * d["lns_ast"]))
X["year"] = 2000 + (X.jd - 2451544.5) / 365.25
print(f"residual rms {np.std(r):.4f} mas; median formal sig {np.median(tr.sig):.4f}; "
      f"median within-transit CCD scatter (sig_scatter) {np.nanmedian(tr.sig_scatter):.4f}")
print(f"sig_scatter / sig: median {np.nanmedian(tr.sig_scatter / tr.sig):.2f}  (1 if CCD-to-CCD scatter matches formal)")
print("\nSpearman correlations of |res| and res with per-transit quantities:")
for col in ["G", "C", "BP", "RP", "sig", "sig_scatter", "n_ccd", "cf_al", "gate_med", "n_gate_change", "ac_rate",
            "zeta", "year", "psi"]:
    if col in X and X[col].notna().sum() > 20:
        ok = X[col].notna()
        r1 = stats.spearmanr(X[col][ok], np.abs(X.res[ok]))
        r2 = stats.spearmanr(X[col][ok], X.res[ok])
        print(f"  {col:14s} |res|: rho={r1.statistic:+.2f} p={r1.pvalue:.1e}   res: rho={r2.statistic:+.2f} p={r2.pvalue:.1e}")
print("\nrms residual by gate:")
print(X.groupby("gate_med").res.agg(["count", "std"]).round(4).to_string())
print("\nrms residual by year:")
print(X.groupby(X.year.astype(int)).res.agg(["count", "std"]).round(4).to_string())
# chromatic term: residual vs colour_factor_al * (C - median C), and vs G-flux relative change along the binary axis
dC = X.C - X.C.median()
for name, reg in {"cf_al*dC": X.cf_al * dC, "dC": dC}.items():
    ok = reg.notna() & X.res.notna()
    A = np.column_stack([reg[ok]])
    w = 1 / (tr.sig[ok] ** 2 + np.exp(2 * d["lns_ast"]))
    b = np.sum(w * A[:, 0] * X.res[ok]) / np.sum(w * A[:, 0] ** 2)
    eb = 1 / np.sqrt(np.sum(w * A[:, 0] ** 2))
    print(f"chromatic regression res ~ b*{name}: b = {b:.4f} ± {eb:.4f} ({b / eb:.1f} sigma)")
X.to_csv(HERE / "results/transit_residuals_fixP.csv", index=False)
