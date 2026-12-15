"""Control analysis: run the T CrB joint astrometric + RV pipeline on EG And, a symbiotic binary with published orbits.

EG And (M giant + WD, P ~ 482 d) has a Gaia DR4 astrometric-only orbit (NssTwoBodyOrbit, solution_type Orbital)
and ground-based spectroscopic orbits. We fit its DR4 epoch astrometry (Golden sample) and DR4 epoch RVS radial
velocities with exactly the code used for T CrB (joint_fit.Model: circular orbit, omega shared by the photocentre
and the giant, five astrometric parameters marginalised, emcee), with the same systematics options, and compare:
  - alpha, i, Omega, parallax, P with the DR4 Orbital solution (independent pipeline, astrometry only);
  - K, gamma, P and the epoch of conjunction with the published spectroscopic orbits;
  - i with published inclination estimates.

    PYTHONPATH=. python tcrb_paper/scripts/control_egand.py [--nsteps 4000]
"""
import argparse
import json
import sys
from pathlib import Path

import emcee
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import chrom_tests as CT  # noqa: E402
import joint_fit as J  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
D = HERE / "data/control_egand"
SID = 369176289048301312
P_LIT = 482.57          # Fekel et al. (2000); Kenyon & Garcia (2016) give 482.5 +- 1.3 (all data)
VARIANTS = {  # name: (fix_P, chrom order, fov terms, per-FoV drift order)
    "plain_Pfix": (P_LIT, -1, False, -1),
    "plain_Pfree": (None, -1, False, -1),
    "chrom2_fov_Pfree": (None, 2, True, -1),
    "chrom2_Pfix": (P_LIT, 2, False, -1),
    "chrom2_fov_Pfix": (P_LIT, 2, True, -1),
    # post-freeze baseline model: per-FoV along-scan offset + quadratic drift and FoV floors; no colour term (EG And's
    # within-transit colour slope is zero, +0.0006 +- 0.0024 um^-1, and it has no epoch XP decomposition)
    "drift2_Pfix": (P_LIT, -1, "floors", 2),
    "drift2_Pfree": (None, -1, "floors", 2),
    # adopted post-freeze model: per-FoV offsets + 4th-order drift of the FoV difference (basic-angle type)
    "ba4_Pfix": (P_LIT, -1, "floors", "ba4"),
    "ba4_Pfree": (None, -1, "floors", "ba4"),
    # adopted since 15 Dec 2026 (revision): 5th-order drift of the FoV difference (BIC-preferred for T CrB)
    "ba5_Pfix": (P_LIT, -1, "floors", "ba5"),
    "ba5_Pfree": (None, -1, "floors", "ba5"),
}
# joint_fit.Model.start() and joint_fit.best_fit() carry T CrB-specific starting values (P = 227.55 d, K = 24.2 km/s,
# gamma = -28 km/s, Omega in {173, 353}); for EG And we start near its published orbit and scan Omega fully.
START = {"alpha": 0.5, "cosi": np.cos(np.radians(70)), "Omega": 100.0, "omega": 0.0, "P": P_LIT, "K": 7.3,
         "lns_ast": np.log(0.2), "lns_ast1": np.log(0.2), "lns_rv": np.log(0.3), "gamma0": -95.0}


def best_fit(m):
    from scipy.optimize import minimize
    p0 = np.array([START[k] for k in m.names])
    f = lambda p: -m.logp(p) if np.isfinite(m.logp(p)) else 1e30  # noqa: E731
    best = None
    for O in (10.0, 100.0, 190.0, 280.0):
        for ci in (np.cos(np.radians(70)), -np.cos(np.radians(70))):
            for om in np.arange(0, 360, 45.0):
                q = p0.copy()
                q[m.names.index("Omega")], q[m.names.index("cosi")], q[m.names.index("omega")] = O, ci, om
                r = minimize(f, q, method="Nelder-Mead", options={"maxiter": 40000, "maxfev": 40000,
                                                                  "xatol": 1e-7, "fatol": 1e-7})
                r = minimize(f, r.x, method="Nelder-Mead", options={"maxiter": 40000, "xatol": 1e-8, "fatol": 1e-8})
                if best is None or r.fun < best.fun:
                    best = r
    return best


def load():
    ea = pd.read_parquet(D / "epoch_astrometry.parquet")
    g = pd.read_parquet(D / "gaia_source.parquet").iloc[0]
    tr = CT.transits(ea, float(g.ra), float(g.dec))
    r = pd.read_parquet(D / "rvs_epoch.parquet")
    r = r[r.rv_validity_flag]
    rvd = pd.DataFrame({"jd": J.GAIA_JD0 + r.obs_time_rv.values, "v": r.radial_velocity.values.astype(float),
                        "e": r.radial_velocity_error.values.astype(float), "set": 0})
    return tr, rvd, g


def run(tr, rvd, fix_P, chrom, fov, nsteps, seed=42, drift=-1):
    cf = tr.cf.values
    J.colour_factor = lambda t, weighted=False: cf
    m = J.Model(tr, rvd, 1, fix_P=fix_P, chrom=chrom, fov_offset=(fov is True), fov_floors=bool(fov),
                P_range=(400.0, 560.0), al_drift=drift if isinstance(drift, int) else -1,
                ba_drift=int(drift[2:]) if isinstance(drift, str) else 0)
    bf = best_fit(m)
    nw, nd = 48, len(bf.x)
    scale = np.where(np.array(m.names) == "P", 0.05, 1e-3)
    p0 = bf.x + scale * np.random.default_rng(seed).standard_normal((nw, nd))
    s = emcee.EnsembleSampler(nw, nd, m.logp)
    s.run_mcmc(p0, nsteps, progress=False)
    chain = s.get_chain(discard=nsteps // 3, thin=10, flat=True)
    dv = J.derived(m, chain)
    P = dv["P_d"]
    # epochs (barycentric JD): maximum recession velocity (omega + M = 0) and conjunction with the giant in front
    # (omega + M = 270 deg, a quarter period earlier), taken near the middle of the Gaia data
    t_maxv = J.T_REF - np.radians(dv["omega_deg"]) / (2 * np.pi) * P
    t_front = t_maxv - P / 4
    out = {k: J.pc(dv[k]) for k in ("alpha_mas", "i_deg", "Omega_deg", "plx_mas", "K_kms", "gamma_gaia", "P_d",
                                   "f_m", "s_ast_mas", "s_rv_kms")}
    if "s_ast1_mas" in dv:
        out["s_ast1_mas"] = J.pc(dv["s_ast1_mas"])
    out["T_maxvel_BJD"] = J.pc(t_maxv)
    out["T_conj_front_BJD"] = J.pc(t_front)
    out["n_ast"], out["n_rv"] = int(len(tr)), int(len(rvd))
    out["acceptance"] = float(np.mean(s.acceptance_fraction))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nsteps", type=int, default=4000)
    ap.add_argument("--variants", default="", help="comma-separated subset; results are merged into the JSON")
    a = ap.parse_args()
    tr, rvd, g = load()
    print(f"EG And: {len(tr)} transits, {len(rvd)} RVs, G = {g.phot_g_mean_mag:.2f}")
    f = HERE / "results/control_egand.json"
    res = json.loads(f.read_text()) if (a.variants and f.exists()) else {}
    todo = a.variants.split(",") if a.variants else list(VARIANTS)
    for name in todo:
        fixP, chrom, fov, drift = VARIANTS[name]
        res[name] = run(tr, rvd, fixP, chrom, fov, a.nsteps, drift=drift)
        print(name, {k: (np.round(v, 3).tolist() if isinstance(v, list) else v) for k, v in res[name].items()})
    nss = pd.read_parquet(D / "nss.parquet") if (D / "nss.parquet").exists() else None
    if nss is not None:
        res["dr4_nss"] = nss.to_dict(orient="records")
    f.write_text(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    main()
