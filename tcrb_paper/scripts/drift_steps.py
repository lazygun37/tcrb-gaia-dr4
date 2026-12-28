"""Does T CrB's inclination change if the field-of-view drift jumps at Gaia's hardware events? (28 Dec 2026, revision)

El-Badry et al. (2026, OpenOrbit, arXiv:2612.30798, App. C) find colour-dependent offsets between Gaia's two telescopes
in thousands of stars, with discontinuities at the decontaminations of 2015 Jun 3 and 2016 Aug 22 and at the refocusing
of 2018 Dec 3. Our baseline describes the difference by a smooth 5th-order polynomial, which cannot jump. Here the
difference P - F is instead piecewise in the four intervals between these events:
  steps         a constant per interval (4 parameters)
  steps+slopes  a constant and a slope per interval (8 parameters)
  steps+poly1/3 constants per interval plus a common polynomial in time (order 1 / 3)
always with one common offset (P + F). Fast linear model of drift_tests.py; BIC from the maximum likelihood with the noise
floor fitted, n = 201 transits. The steps at the three dates are reported with their significance.

    PYTHONPATH=. python tcrb_paper/scripts/drift_steps.py
"""
import json
import sys
from pathlib import Path

import numpy as np
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).parent))
import chrom_tests as CT  # noqa: E402
import drift_tests as DT  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
EVENTS = Time(["2015-06-03", "2016-08-22", "2018-12-03"]).jd


def columns(tr, model):
    """Design columns of the field-of-view terms (without the common offset, which is column 0)."""
    s = np.where(tr.fov.values, -1.0, 1.0)                       # +1 preceding, -1 following: half the difference
    tau = (tr.jd.values - CT.T_ASTROM) / 365.25
    seg = np.digitize(tr.jd.values, EVENTS)
    step = [s * (seg == k) for k in range(4)]
    if model.startswith("poly"):
        return [np.ones(len(s))] + [s * tau ** k for k in range(int(model[4:]) + 1)]
    out = [np.ones(len(s))] + step
    if model == "steps+slopes":
        out += [s * (seg == k) * (tau - tau[seg == k].mean()) for k in range(4)]
    elif model.startswith("steps+poly"):
        out += [s * tau ** k for k in range(1, int(model[-1]) + 1)]
    return out


def fit(tr, w, model):
    """Fit orbit + astrometry + field-of-view terms; returns i with 16-84 per cent range, floor, -2 ln L, k and coefs."""
    X = np.column_stack([DT.design(tr, -1)] + (columns(tr, model) if model else []))
    sg, m = tr.sig.values, np.ones(len(w), bool)
    # maximum-likelihood noise floor on a grid (fit_jitter uses chi2 = dof, which is not a maximum likelihood)
    grid = np.linspace(0.02, 0.2, 361)
    m2 = [(lambda v, c: c + np.sum(np.log(v)))(sg ** 2 + s ** 2, DT.wls(X, w, np.hypot(sg, s), m)[2]) for s in grid]
    s = grid[int(np.argmin(m2))]
    c, C, *_ = DT.wls(X, w, np.hypot(sg, s), m)
    d = np.random.default_rng(1).multivariate_normal(c[5:9], C[5:9, 5:9], 6000)
    al, inc = DT.thiele_innes_to_campbell(d[:, 1], d[:, 0], d[:, 3], d[:, 2])[:2]
    k = X.shape[1] + 1
    return dict(i=np.percentile(inc, [16, 50, 84]).round(2).tolist(), alpha=float(np.median(al)), plx=float(c[4]), floor=float(s),
                m2lnL=float(min(m2)), k=k, bic=float(min(m2) + k * np.log(len(w)))), c, C


def main():
    tr = DT.load_tcrb()
    w = tr.w.values - tr.xp_shift.values
    out = {}
    for model in ("", "poly4", "poly5", "poly6", "steps", "steps+poly1", "steps+poly3", "steps+slopes"):
        r, c, C = fit(tr, w, model)
        out[model or "none"] = r
        print(f"{model or 'none':13s}", r)
    b = out["poly5"]["bic"]
    print({k: round(v["bic"] - b, 1) for k, v in out.items()})
    # jumps of the P - F difference at the three events, on top of a smooth 5th-order polynomial
    tau = (tr.jd.values - CT.T_ASTROM) / 365.25
    s = np.where(tr.fov.values, -1.0, 1.0)
    X = np.column_stack([DT.design(tr, -1), np.ones(len(s)), *[s * tau ** k for k in range(6)],
                         *[s * (tr.jd.values > e) for e in EVENTS]])
    fl = out["poly5"]["floor"]
    sg, m = np.hypot(tr.sig.values, fl), np.ones(len(w), bool)
    c, C, chi2, _ = DT.wls(X, w, sg, m)
    c0, _, chi20, _ = DT.wls(X[:, :-3], w, sg, m)
    jumps = [[float(2e3 * c[-3 + j]), float(2e3 * np.sqrt(C[-3 + j, -3 + j]))] for j in range(3)]
    A, B, F, G = c[6], c[5], c[8], c[7]
    out["poly5+jumps"] = dict(jumps_uas=jumps, dchi2=float(chi20 - chi2), i=float(DT.thiele_innes_to_campbell(A, B, F, G)[1]))
    print("jumps (P - F) on top of poly5 [uas]:", np.round(jumps, 0).tolist(), "dchi2 for 3:", round(chi20 - chi2, 1), "i", out["poly5+jumps"]["i"])
    (HERE / "results/drift_steps.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
