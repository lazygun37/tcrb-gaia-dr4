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
    js = json.loads((HERE / "results/joint_xpfix_badrift4_fdxp.json").read_text())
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
    out["2017-09-29"] = s[s.date == "2017-09-29"][["centroid_kms", "v_wd_rel_q0.72"]].round(1).to_dict("records")
    d.to_csv(HERE / "results/rvs_caii_epochs.csv", index=False)
    (HERE / "results/rvs_caii_centroid.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(3.8, 3.0))
    ax.scatter(s["v_wd_rel_q0.72"], s.centroid_kms, s=10 + 0.4 * s.ew_excess_kms, c=100 * s.fhot, cmap="viridis", lw=0)
    e = s.date == "2017-09-29"
    ax.scatter(s["v_wd_rel_q0.72"][e], s.centroid_kms[e], s=60, facecolor="none", edgecolor="#D55E00", lw=1.2,
               label="2017-09-29")
    xx = np.linspace(-45, 45, 10)
    ax.plot(xx, xx, color="0.5", lw=0.8, ls="--", label="emission moves with the WD")
    ax.axhline(0, color="0.7", lw=0.5)
    ax.set_xlabel("WD velocity relative to the giant [km s$^{-1}$]")
    ax.set_ylabel("Ca II emission centroid [km s$^{-1}$]")
    r = out["q=0.72"]
    ax.set_title(f"Ca II emission vs WD motion (Spearman {r['spearman']:.2f}, n = {r['n']})", fontsize=8)
    ax.legend(fontsize=6.5, frameon=False, loc="upper left")
    fig.savefig(HERE / "figures/diag_rvs_caii_centroid.png", dpi=170, bbox_inches="tight")
    print("wrote figures/diag_rvs_caii_centroid.png")


if __name__ == "__main__":
    main()
