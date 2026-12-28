"""Orbital phase of the Ca II emission's velocity curve (28 Dec 2026, revision).

The earlier test (rvs_caii_centroid.py) correlated the centroid with the WD's velocity, i.e. assumed the WD's phase.
Here the phase is free: v(phi) - gamma = c0 - S sin(2 pi phi) + C cos(2 pi phi), phi = 0 with the giant in front, fitted
to the means of the observing bursts (equal weights: the burst-to-burst scatter far exceeds the errors). The WD's own
curve has S = +q K_RG, C = 0 (maximum recession at phi = 0.75). Uncertainties: bootstrap over bursts.
The same fit is repeated for sub-samples and centroid windows, since the centroid of a blend depends on both.

    PYTHONPATH=. python tcrb_paper/scripts/caii_phase.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
P, T_MAXV, T_FRONT = 227.5494, 2455427.51, 2455370.61


def fit(ph, v):
    """Least-squares sinusoid: returns offset c0, amplitude and phase of maximum velocity."""
    A = np.column_stack([np.ones(len(ph)), -np.sin(2 * np.pi * ph), np.cos(2 * np.pi * ph)])
    c, S, C = np.linalg.lstsq(A, v, rcond=None)[0]
    return c, np.hypot(S, C), (0.75 + np.arctan2(C, S) / (2 * np.pi)) % 1, A @ np.array([c, S, C])


def main():
    K = json.loads((HERE / "results/joint_xpfix_badrift5_fdxp_q.json").read_text())["best_fit"]["K"]
    d = pd.read_csv(HERE / "results/rvs_caii_epochs.csv")
    z = np.load(HERE / "results/rvs_caii_profiles.npz")
    vg, prof = z["vgrid"], z["prof"]
    base = np.median(prof[(d.fhot < 0.2).values], axis=0)
    vrg = K * np.cos(2 * np.pi * (d.jd.values - T_MAXV) / P)
    out = {}
    for thr in (10, 15, 20):
        for win in (150, 200, 250):
            w = np.abs(vg) <= win
            p = np.clip(prof - base, 0, None)[:, w]
            with np.errstate(invalid="ignore"):          # epochs without any excess have no centroid
                d["cb"] = p @ vg[w] / p.sum(axis=1) + vrg
            d["phase"] = ((d.jd - T_FRONT) / P) % 1
            s = d[d.ew_excess_kms > thr].sort_values("jd").copy()   # time order is needed to find the bursts
            s["burst"] = np.cumsum(np.r_[0, np.diff(s.jd.values) > 5])
            b = s.groupby("burst")[["phase", "cb"]].mean()
            c0, A, pm, mod = fit(b.phase.values, b.cb.values)
            rng = np.random.default_rng(2)
            bs = []
            for _ in range(3000):
                i = rng.integers(0, len(b), len(b))
                if len(np.unique(i)) < 5:
                    continue
                f = fit(b.phase.values[i], b.cb.values[i])
                bs.append((f[0], f[1], (f[2] - pm + 0.5) % 1 - 0.5))
            lo, hi = np.percentile(bs, [16, 84], axis=0)
            # F test of the extra (cosine) term against a curve locked to the WD's phase
            A1 = np.column_stack([np.ones(len(b)), -np.sin(2 * np.pi * b.phase)])
            r1 = b.cb - A1 @ np.linalg.lstsq(A1, b.cb, rcond=None)[0]
            r2 = b.cb - mod
            r0 = b.cb - b.cb.mean()
            out[f"EW>{thr}, |v|<{win}"] = dict(n_epochs=len(s), n_bursts=len(b), offset=c0, amp=A, phase_max=pm,
                offset_68=[lo[0], hi[0]], amp_68=[lo[1], hi[1]], phase_max_68=[pm + lo[2], pm + hi[2]],
                rms_const=float(r0.std()), rms_WDphase=float(r1.std()), rms_free=float(r2.std()),
                F_free_vs_WDphase=float((r1 @ r1 - r2 @ r2) / (r2 @ r2 / (len(b) - 3))))
    for k, v in out.items():
        print(k, {a: np.round(x, 2).tolist() for a, x in v.items()})
    (HERE / "results/caii_phase.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
