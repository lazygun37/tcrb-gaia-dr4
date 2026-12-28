"""Does the Ca II emission move with the white dwarf? (7 Dec 2026)

For each RVS epoch with a clear Ca II excess, take the stacked residual profile (mean of the three lines, giant rest
frame; rvs_caii_epochs.py) minus the low-f_hot reference profile, and compute its emission-weighted centroid within
+-200 km/s. Compare with the WD's velocity relative to the giant, v_WD - v_RG = -(1 + q)(v_RG - gamma), from the
baseline orbit (q = M_RG/M_WD; 0.72 for M_RG = 0.93, M_WD = 1.30).

    PYTHONPATH=. python tcrb_paper/scripts/rvs_caii_centroid.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parents[1]
P, T_MAXV = 227.5494, 2455427.51


def main():
    js = json.loads((HERE / "results/joint_xpfix_badrift5_fdxp_q.json").read_text())
    K, gam = js["best_fit"]["K"], js["best_fit"]["gamma0"]
    z = np.load(HERE / "results/rvs_caii_profiles.npz")
    d = pd.read_csv(HERE / "results/rvs_caii_epochs.csv")
    v, prof = z["vgrid"], z["prof"]
    base = np.median(prof[(d.fhot < 0.2).values], axis=0)
    w = np.abs(v) <= 200
    vrg = K * np.cos(2 * np.pi * (d.jd.values - T_MAXV) / P)              # giant velocity relative to gamma
    out = {}
    for q in (0.61, 0.72, 0.79):
        d[f"v_wd_rel_q{q}"] = -(1 + q) * vrg
    cen, amp = [], []
    for k in range(len(d)):
        p = np.clip(prof[k] - base, 0, None)[w]
        cen.append(float(np.sum(p * v[w]) / np.sum(p)) if p.sum() > 0 else np.nan)
        amp.append(float(np.sum(p) * 10))
    d["centroid_kms"], d["emission_kms"] = cen, amp
    s = d[(d.ew_excess_kms > 10) & np.isfinite(d.centroid_kms)]
    for q in (0.61, 0.72, 0.79):
        x, y = s[f"v_wd_rel_q{q}"], s.centroid_kms
        k = np.polyfit(x, y, 1)
        out[f"q={q}"] = {"n": int(len(s)), "spearman": float(spearmanr(x, y)[0]), "p": float(spearmanr(x, y)[1]),
                         "slope": float(k[0]), "offset": float(k[1])}
    out["giant_velocity_only_spearman"] = float(spearmanr(-vrg[s.index], s.centroid_kms)[0])
    # Revision (15 Dec 2026, after an external audit): in the giant's frame, gas at rest in the binary frame moves as
    # -(v_RG - gamma) and gas moving with the WD as -(1+q)(v_RG - gamma), so the rank correlation above cannot tell
    # them apart. Decisive test: in the barycentric frame (relative to gamma), fit centroid = a + b (v_WD - gamma),
    # v_WD - gamma = -q (v_RG - gamma). b = 1: moves with the WD; b = 0: at rest; b = -1/q: moves with the giant.
    # Epochs come in bursts of a few days, so they are not independent: also fit the per-burst means.
    q = 0.72
    cb = s.centroid_kms.values + vrg[s.index]                         # barycentric centroid relative to gamma
    vwd = -q * vrg[s.index]
    o = np.argsort(s.jd.values)                                       # epochs are not time-ordered in the table
    burst = np.empty(len(o), int)
    burst[o] = np.cumsum(np.r_[0, np.diff(s.jd.values[o]) > 5])            # new burst after a gap of > 5 d
    bd = pd.DataFrame({"burst": burst, "cb": cb, "vwd": vwd}).groupby("burst").mean()

    def slope(x, y, nboot=4000, seed=3):
        b = np.polyfit(x, y, 1)[0]
        rng = np.random.default_rng(seed)
        bs = [np.polyfit(x[i], y[i], 1)[0] for i in (rng.integers(0, len(x), len(x)) for _ in range(nboot))]
        return float(b), [float(v) for v in np.percentile(bs, [16, 84])]

    be, be_ci = slope(vwd, cb)
    bb, bb_ci = slope(bd.vwd.values, bd.cb.values)
    out["barycentric_q0.72"] = {
        "epochs": {"n": int(len(s)), "spearman": float(spearmanr(vwd, cb)[0]), "p": float(spearmanr(vwd, cb)[1]),
                   "slope": be, "slope_16_84": be_ci},
        "bursts": {"n": int(len(bd)), "spearman": float(spearmanr(bd.vwd, bd.cb)[0]),
                   "p": float(spearmanr(bd.vwd, bd.cb)[1]), "slope": bb, "slope_16_84": bb_ci},
        "expected_slope": {"with_WD": 1.0, "at_rest": 0.0, "with_giant": -1 / q}}
    out["2017-09-29"] = s[s.date == "2017-09-29"][["centroid_kms", "v_wd_rel_q0.72"]].round(1).to_dict("records")
    d.to_csv(HERE / "results/rvs_caii_epochs.csv", index=False)
    (HERE / "results/rvs_caii_centroid.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # Revision (15 Dec 2026): plot the barycentric test, with epochs (small) and per-burst means (large)
    fig, ax = plt.subplots(figsize=(3.8, 3.0))
    ax.scatter(vwd, cb, s=8, c=100 * s.fhot, cmap="viridis", lw=0, alpha=0.6, label="epochs")
    ax.scatter(bd.vwd, bd.cb, s=34, color="k", marker="s", label="burst means")
    e = (s.date == "2017-09-29").values
    ax.scatter(vwd[e], cb[e], s=60, facecolor="none", edgecolor="#D55E00", lw=1.2, label="2017-09-29")
    xx = np.linspace(-20, 20, 10)
    x0, y0 = bd.vwd.mean(), bd.cb.mean()                               # expected slopes, through the burst mean
    for b_, ls, lab in ((1.0, "--", "slope 1: moves with the WD"), (0.0, ":", "slope 0: at rest"),
                        (-1 / q, "-.", "slope $-1/q$: moves with the giant")):
        ax.plot(xx, y0 + b_ * (xx - x0), color="0.5", lw=0.8, ls=ls, label=lab)
    ax.plot(xx, y0 + bb * (xx - x0), color="k", lw=1.0, label=f"fit to bursts: slope {bb:.1f}")
    ax.set_xlabel(r"WD velocity $v_{\rm WD}-\gamma$ ($q = 0.72$) [km s$^{-1}$]")
    ax.set_ylabel(r"Ca II centroid $-\gamma$ [km s$^{-1}$]")
    r = out["barycentric_q0.72"]["bursts"]
    ax.set_title(f"Ca II emission vs WD motion (bursts: Spearman {r['spearman']:.2f}, n = {r['n']})", fontsize=8)
    ax.legend(fontsize=5.5, frameon=False, loc="lower right")
    fig.savefig(HERE / "figures/diag_rvs_caii_centroid.png", dpi=170, bbox_inches="tight")
    print("wrote figures/diag_rvs_caii_centroid.png")


if __name__ == "__main__":
    main()
