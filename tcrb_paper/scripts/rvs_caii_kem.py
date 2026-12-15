"""Feasibility: semi-amplitude of the Ca II emission from its velocity centroids (7 Dec 2026).

If the emission moves anti-phased with the giant (with the WD), its velocity relative to the giant is
    c_k = c0 - (1 + K_em / K_RG) (v_RG,k - gamma),
with the phase fixed by the giant's orbit. Fit c0 and K_em to the centroids of rvs_caii_centroid.py (epochs with a
Ca II excess > 10 km/s), with a bootstrap over epochs and over observing bursts (epochs within 5 d grouped), since
the bursts are the independent units. Expected K_WD = q K_RG = 14.8 / 17.4 / 19.1 km/s for q = 0.61 / 0.72 / 0.79.

    PYTHONPATH=. python tcrb_paper/scripts/rvs_caii_kem.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
P, T_MAXV = 227.5494, 2455427.51


def fit(vrg, c, K):
    A = np.column_stack([np.ones_like(vrg), -vrg])
    (c0, s), *_ = np.linalg.lstsq(A, c, rcond=None)
    return c0, (s - 1) * K


def main():
    js = json.loads((HERE / "results/joint_xpfix_badrift5_fdxp_q.json").read_text())
    K = js["best_fit"]["K"]
    d = pd.read_csv(HERE / "results/rvs_caii_epochs.csv")
    s = d[(d.ew_excess_kms > 10) & np.isfinite(d.centroid_kms)].sort_values("jd").reset_index(drop=True)
    vrg = K * np.cos(2 * np.pi * (s.jd.values - T_MAXV) / P)
    c = s.centroid_kms.values
    c0, kem = fit(vrg, c, K)
    burst = np.cumsum(np.r_[1, np.diff(s.jd.values) > 5])
    rng = np.random.default_rng(3)
    be, bb = [], []
    for _ in range(4000):
        i = rng.integers(0, len(s), len(s))
        be.append(fit(vrg[i], c[i], K)[1])
        ub = np.unique(burst)
        pick = rng.choice(ub, len(ub))
        j = np.concatenate([np.where(burst == b)[0] for b in pick])
        if np.ptp(vrg[j]) > 5:
            bb.append(fit(vrg[j], c[j], K)[1])
    phase = ((s.jd.values - T_MAXV) / P) % 1
    out = {"n_epochs": int(len(s)), "n_bursts": int(burst.max()), "K_em": float(kem), "offset_c0": float(c0),
           "K_em_boot_epochs": np.percentile(be, [16, 50, 84]).round(1).tolist(),
           "K_em_boot_bursts": np.percentile(bb, [16, 50, 84]).round(1).tolist(),
           "phases_by_burst": [round(float(np.mean(phase[burst == b])), 2) for b in np.unique(burst)],
           "expected_K_WD": {q: round(q * K, 1) for q in (0.61, 0.72, 0.79)}}
    (HERE / "results/rvs_caii_kem.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
