"""How robust is T CrB's inclination? Data splits, a visit bootstrap and a mis-specified drift (28 Dec 2026, revision).

All tests use the fast linear model of drift_tests.py (fixed period; orbit, astrometry and drift linear; one noise
floor), which reproduces the full joint fit (64.9 against 64.6 deg).
  1. splits: each field of view alone, each half of the mission, each calendar year left out;
  2. bootstrap over visits (transits within 5 d of each other), which allows for noise shared by a visit;
  3. injection with a drift shape that is NOT the fitted one: T CrB's orbit plus the drift found with other models
     (difference polynomials of order 3 and 6; separate cubics and quartics per field of view) is injected into the
     real abscissae of the five control stars and fitted with the baseline (order 5) model. The published injection
     tests use the baseline shape itself, so they cannot reveal errors from a wrong shape.

    PYTHONPATH=. python tcrb_paper/scripts/inclination_robustness.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import chrom_tests as CT  # noqa: E402
import drift_tests as DT  # noqa: E402

HERE = Path(__file__).resolve().parents[1]


def pc(x):
    """Median and 16-84 per cent half-intervals."""
    a, b, c = np.percentile(x, [16, 50, 84])
    return [float(b), float(c - b), float(b - a)]


def fit(tr, w, drift=DT.DRIFT, nmc=0):
    return DT.fit(tr, w, drift, nmc=nmc)


def main():
    tr = DT.load_tcrb()
    tr = tr.sort_values("jd").reset_index(drop=True)
    w = tr.w.values - tr.xp_shift.values
    out = {"all": fit(tr, w, nmc=4000)["i_pc"]}

    # 1. splits. One field of view alone has no difference drift: use a polynomial of the same order for that field
    yr = 2000 + (tr.jd.values - 2451544.5) / 365.25
    fov = tr.fov.values
    for name, m in (("preceding", ~fov), ("following", fov)):
        t = tr[m].reset_index(drop=True)
        X = DT.design(t, -1)
        tau = (t.jd.values - CT.T_ASTROM) / 365.25
        X = np.column_stack([X] + [tau ** k for k in range(6)])       # offset + 5th-order drift of this field
        s = DT.fit_jitter(X, w[m], t.sig.values, np.ones(m.sum(), bool))
        c, C, *_ = DT.wls(X, w[m], np.hypot(t.sig.values, s), np.ones(m.sum(), bool))
        d = np.random.default_rng(0).multivariate_normal(c[5:9], C[5:9, 5:9], 4000)
        i = DT.thiele_innes_to_campbell(d[:, 1], d[:, 0], d[:, 3], d[:, 2])[1]
        out[name] = np.percentile(i, [16, 50, 84]).tolist()
    mid = np.median(tr.jd)
    for name, m in (("first half", tr.jd.values < mid), ("second half", tr.jd.values >= mid)):
        # a half needs a lower drift order: 5th order over 2.5 yr is degenerate with the orbit and proper motion
        out[name] = fit(tr[m].reset_index(drop=True), w[m], "ba3", nmc=4000)["i_pc"]
    out["leave one year out"] = {str(y): fit(tr[yr.astype(int) != y].reset_index(drop=True), w[yr.astype(int) != y])["i"]
                                 for y in range(2015, 2020)}

    # 2. bootstrap over visits
    visit = np.cumsum(np.r_[0, np.diff(tr.jd.values) > 5])
    groups = [np.where(visit == v)[0] for v in np.unique(visit)]
    rng = np.random.default_rng(4)
    bs = []
    for _ in range(1000):
        k = np.concatenate([groups[j] for j in rng.integers(0, len(groups), len(groups))])
        bs.append(fit(tr.iloc[k].reset_index(drop=True), w[k])["i"])
    out["visit bootstrap"] = {"n_visits": len(groups), "i": pc(bs)}

    # 3. injection of other drift shapes, fitted with the baseline model
    ctrl = DT.load_controls()
    po = json.loads((HERE / "results/joint_xpfix_badrift5_fdxp_q.json").read_text())["posterior"]
    al, om, Om, i0 = po["alpha_mas"][0], po["omega_deg"][0], po["Omega_deg"][0], po["i_deg"][0]
    floor = float(np.sqrt(0.5 * (po["s_ast_mas"][0] ** 2 + po["s_ast1_mas"][0] ** 2)))
    out["injection"] = {}
    for shape in ("ba5", "ba3", "ba6", 3, 4):
        f = fit(tr, w, shape)
        di = []
        for sid, (t, g, c) in ctrl.items():
            extra = np.sqrt(max(floor ** 2 - fit(t, t.w.values, -1)["floor"] ** 2, 0))
            for _ in range(100):
                y = (t.w.values + CT.orbit_signal(t, al, i0, Om, om) + DT.drift_signal(t, f["extra"], shape)
                     + rng.normal(0, extra, len(t)))
                di.append(fit(t, y)["i"] - i0)
        out["injection"][str(shape)] = {"i_with_this_drift": f["i"], "bias_of_baseline_fit": pc(di)}
    print(json.dumps(out, indent=1))
    (HERE / "results/inclination_robustness.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
