"""Eclipse geometry of T CrB at the Gaia inclination.

For a Roche-lobe-filling giant (and, for comparison, a spherical giant of R = 63.5 Rsun; Hinkle et al. 2025), find
(i) the minimum inclination at which the WD itself is eclipsed at conjunction (giant in front),
(ii) the maximum inclination at which no point of an accretion-disc rim of radius r_d is eclipsed at any phase,
(iii) the fraction of the (flat, uniform) disc area hidden at conjunction at the Gaia inclination,
for the giant masses used in the paper, with M_WD from f(m)/sin^3 i at the Gaia inclination, and
(iv) an empirical test with the DR4 XP decomposition (baseline xp_hotfrac_bb_E0.10): the hot-continuum G flux of
each visit within 0.04 in phase of either conjunction, divided by the median of the epochs within +-60 d (the visit
itself excluded). An eclipse would show as deficits near the conjunction with the giant in front only.

Units: separation a = 1, giant at the origin, WD at (1, 0, 0), z along the orbital angular momentum.

    python tcrb_paper/scripts/eclipse_geometry.py
"""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parents[1]
P_YR = 227.5494 / 365.25
RSUN_AU = 1 / 215.032
_DS = json.loads((HERE / "results/derived_summary_xpfix_badrift5_fdxp_q.json").read_text())   # baseline (derived.py)
F_SIN3I = _DS["f_over_sin3i"][0]           # f(m)/sin^3 i at the Gaia inclination
I_GAIA, I_ERR = _DS["i_deg"][0], 0.5 * (_DS["i_deg"][1] + _DS["i_deg"][2])
R_HINKLE = 63.5            # Rsun


def mwd_for(mrg):
    return brentq(lambda m: m ** 3 / (m + mrg) ** 2 - F_SIN3I, 0.3, 5)


class Roche:
    def __init__(self, q):          # q = M_RG / M_WD
        self.mu2 = 1 / (1 + q)      # WD mass fraction; CoM at x = mu2
        self.mu1 = 1 - self.mu2
        dphi = lambda x: self.mu1 / x ** 2 - self.mu2 / (1 - x) ** 2 - (x - self.mu2)  # noqa: E731
        self.xL1 = brentq(dphi, 1e-3, 1 - 1e-3)
        self.phiL1 = self.phi(np.array([self.xL1]), np.array([0.0]), np.array([0.0]))[0]

    def phi(self, x, y, z):
        r1 = np.sqrt(x ** 2 + y ** 2 + z ** 2)
        r2 = np.sqrt((x - 1) ** 2 + y ** 2 + z ** 2)
        return -self.mu1 / r1 - self.mu2 / r2 - 0.5 * ((x - self.mu2) ** 2 + y ** 2)

    def inside(self, x, y, z):
        # every point of the lobe lies within x_L1 of the giant's centre (L1 is its farthest point); this also
        # excludes the region outside the outer critical surface where the centrifugal term makes phi < phi_L1
        return (self.phi(x, y, z) <= self.phiL1) & (x ** 2 + y ** 2 + z ** 2 <= self.xL1 ** 2)

    def r_eq(self):
        """Volume-equivalent radius of the lobe (Monte Carlo)."""
        rng = np.random.default_rng(1)
        p = rng.uniform(-1, 1, (400000, 3)) * np.array([1, 0.7, 0.7])
        v = 2 * 1.4 * 1.4 * np.mean(self.inside(*p.T))
        return (3 * v / (4 * np.pi)) ** (1 / 3)


def los(i_deg, phase):
    """Unit vector to the observer; phase 0 = conjunction with the giant in front (observer beyond the giant)."""
    i, t = np.radians(i_deg), 2 * np.pi * phase
    return np.array([-np.sin(i) * np.cos(t), -np.sin(i) * np.sin(t), np.cos(i)])


def hidden(points, n, occ):
    """Boolean per point: is the ray from the point towards the observer blocked by the giant?"""
    s = np.linspace(0, 2.5, 600)
    ray = points[:, None, :] + s[None, :, None] * n[None, None, :]
    return occ(ray[..., 0], ray[..., 1], ray[..., 2]).any(axis=1)


def disc_points(rd, n=4000, rng=np.random.default_rng(2)):
    rho = rd * np.sqrt(rng.uniform(0, 1, n))
    th = rng.uniform(0, 2 * np.pi, n)
    return np.column_stack([1 + rho * np.cos(th), rho * np.sin(th), np.zeros(n)])


def rim_points(rd, n=360):
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return np.column_stack([1 + rd * np.cos(th), rd * np.sin(th), np.zeros(n)])


def i_crit(pts, occ, phases=np.linspace(-0.1, 0.1, 21)):
    """Smallest inclination at which any of pts is eclipsed at any of the phases."""
    f = lambda i: max(hidden(pts, los(i, ph), occ).any() for ph in phases) - 0.5  # noqa: E731
    lo, hi = 30.0, 90.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if f(mid) > 0 else (mid, hi)
    return 0.5 * (lo + hi)


def xp_conjunction_check(tag="bb_E0.10", t_conj=2455029.0 - 227.5494 / 2, dphi=0.04):
    """Hot-continuum flux of visits near conjunction relative to the surrounding epochs (see module docstring)."""
    import pandas as pd
    P = 227.5494
    x = pd.read_csv(HERE / f"results/xp_hotfrac_{tag}.csv").sort_values("jd").reset_index(drop=True)
    x["F"] = x.G_continuum * x.gflux
    x["visit"] = np.cumsum(np.r_[0, np.diff(x.jd) > 1])
    v = x.groupby("visit").agg(jd=("jd", "mean"), F=("F", "mean"))
    v["ph"] = ((v.jd - t_conj) / P) % 1
    v["ratio"] = [r.F / np.median(x.F[(np.abs(x.jd - r.jd) < 60) & (np.abs(x.jd - r.jd) > 1)]) for r in v.itertuples()]
    v["year"] = 2000 + (v.jd - 2451544.5) / 365.25
    front = v[np.minimum(v.ph, 1 - v.ph) < dphi]
    behind = v[np.abs(v.ph - 0.5) < dphi]
    return {"tag": tag, "giant_in_front": {"year": front.year.round(2).tolist(), "ratio": front.ratio.round(2).tolist()},
            "giant_behind": {"year": behind.year.round(2).tolist(), "ratio": behind.ratio.round(2).tolist()},
            "all_visits_ratio_16_84": np.percentile(v.ratio, [16, 84]).round(2).tolist()}


def main():
    out = {}
    for mrg in (0.69, 0.93, 1.12):
        mwd = mwd_for(mrg)
        q = mrg / mwd
        a_au = ((mrg + mwd) * P_YR ** 2) ** (1 / 3)
        a_rs = a_au / RSUN_AU
        R = Roche(q)
        occ_roche = R.inside
        rs = R_HINKLE / a_rs
        occ_sph = lambda x, y, z: x ** 2 + y ** 2 + z ** 2 <= rs ** 2  # noqa: E731
        wd = np.array([[1.0, 0.0, 0.0]])
        row = dict(M_RG=mrg, M_WD=round(mwd, 3), q=round(q, 3), a_Rsun=round(a_rs, 1),
                   R_L_Rsun=round(R.r_eq() * a_rs, 1),
                   i_min_WD_roche=round(i_crit(wd, occ_roche, [0.0]), 2),
                   i_min_WD_sphere=round(np.degrees(np.arccos(rs)), 2))
        for rd_rs in (20, 40, 58):
            rd = rd_rs / a_rs
            row[f"i_max_uneclipsed_rim{rd_rs}_roche"] = round(i_crit(rim_points(rd), occ_roche), 2)
            for ii in (I_GAIA - I_ERR, I_GAIA, I_GAIA + I_ERR):
                row[f"disc{rd_rs}_hidden_frac_i{ii:.1f}"] = round(float(hidden(disc_points(rd), los(ii, 0), occ_roche).mean()), 3)
        out[f"M_RG_{mrg}"] = row
        print(json.dumps(row))
    out["xp_conjunction_check"] = xp_conjunction_check()
    print(json.dumps(out["xp_conjunction_check"]))
    (HERE / "results/eclipse_geometry.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
