"""Joint fit of T CrB's Gaia DR4 epoch astrometry and DR4 epoch RVS radial velocities (circular orbit).

Astrometry (along-scan abscissa w_k, mas; scan angle psi):
    w = da* sin psi + dd cos psi + tau (pma* sin psi + pmd cos psi) + plx pf
        + (B X + G Y) sin psi + (A X + F Y) cos psi
RVs (giant):  v = gamma + K cos(omega + M),   M = 2 pi (t - T_ref) / P,   X = cos M, Y = sin M
A, B, F, G are the Thiele-Innes constants of (alpha, i, Omega, omega), with dayzero.epochfit's
convention (Halbwachs+23, the one Gaia uses for AstroSpectroSB1); omega is shared by the
photocentre and the giant (the photocentre follows the giant as long as f_d > mu).

The 5 linear astrometric parameters are marginalised analytically (flat priors). Free:
alpha, cos i, Omega, omega, P, K, gamma, ln s_ast, ln s_rv (noise floors added in quadrature).

    python tcrb_paper/scripts/joint_fit.py [--lit-rv FILE] [--fix-P P] [--chrom N | --chrom-year] [--chrom-phase H] [--fov-offset] [--fov-floors] [--fd-xp CSV] [--chrom-xp CSV] [--nsteps N] [--tag NAME]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import emcee
import numpy as np
import pandas as pd
from scipy.optimize import minimize

from dr4triples.dayzero.epochfit import campbell_to_thiele_innes

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parents[1]
T_REF = 2457389.0          # arbitrary phase reference near the middle of the Gaia data (2016 Jan)
T_ASTROM = 2457936.875     # J2017.5, reference epoch of the 5 astrometric parameters
NU_USED = 1.3305           # T CrB nu_eff_used_in_astrometry in DR4 [um^-1]
AU_KM = 1.495978707e8
GAIA_JD0 = 2455197.5       # Gaia time origin (J2010.0, TCB days)


# Data-quality exclusions, applied by load() unless keep_all=True (audit and leave-one-out test, 15 Dec 2026).
EXCLUDE_TRANSITS = {
    31823143558222120: "2015.40, the only gate-10 transit: removing it raises lnL by 12.3 (next largest of 202: 2.0) "
                       "and moves i by -1.3 deg (next largest: 0.5); a ~5 sigma outlier",
}


def load(lit_rv: str | None, keep_all: bool = False):
    tr = pd.read_csv(ROOT / "output/gaiadr4/dayzero/epoch/T_CrB_transits.csv")
    if not keep_all:
        tr = exclude(tr, EXCLUDE_TRANSITS)
    rv = pd.read_parquet(HERE / "data/RvsEpochParametersSingle.parquet")
    rv = rv[rv.rv_validity_flag].copy()
    rvd = pd.DataFrame({"jd": GAIA_JD0 + rv.obs_time_rv.values, "v": rv.radial_velocity.values.astype(float),
                        "e": rv.radial_velocity_error.values.astype(float), "set": 0})
    sets = ["Gaia RVS"]
    if lit_rv:
        lt = pd.read_csv(lit_rv)
        for j, (name, g) in enumerate(lt.groupby("set"), start=1):
            rvd = pd.concat([rvd, pd.DataFrame({"jd": g.jd, "v": g.v, "e": g.e, "set": j})], ignore_index=True)
            sets.append(name)
    return tr, rvd, sets


def colour_factor(tr, weighted=False):
    """Per-transit mean colour_factor_al over the CCDs used by AGIS (mas per um^-1). weighted=True uses the same
    1/sigma^2 CCD weights as the transit abscissa (the exact projection of a common Delta nu onto w); the free
    chromatic terms of the frozen version used the plain mean."""
    ea = pd.read_parquet(HERE / "data/EpochAstrometryGoldenSample.parquet").set_index("transit_id")
    cf = []
    for tid in tr.transit_id.values:
        e = ea.loc[tid]
        u = np.asarray(e.used_by_agis_al, bool)
        c = np.asarray(e.colour_factor_al, float)[u]
        wt = 1 / np.asarray(e.centroid_pos_error_al, float)[u] ** 2 if weighted else np.ones(len(c))
        cf.append(np.sum(wt * c) / np.sum(wt))
    return np.array(cf)


class Model:
    def __init__(self, tr, rvd, nsets, fix_P=None, chrom=-1, chrom_year=False, fd_xp=None, mu=0.34, chrom_phase=0,
                 fov_offset=False, fov_floors=False, P_range=(220.0, 235.0), free_lambda=False, chrom_xp=None, xp_zero=None, al_drift=-1, ba_drift=0):
        self.t = tr.jd.values
        self.w = tr.w.values
        self.sig = tr.sig.values
        sp, cp = np.sin(tr.psi.values), np.cos(tr.psi.values)
        tau = (self.t - T_ASTROM) / 365.25
        self.sp, self.cp = sp, cp
        self.X5 = np.column_stack([sp, cp, tau * sp, tau * cp, tr.pf.values])
        # photocentre amplitude per transit: alpha_k = alpha * (f_d,k - mu) / (mean f_d - mu), with the giant's
        # G-band fraction f_d,k = 1 - f_hot,k from the epoch XP decomposition (xp_hotfrac.py)
        self.scale = np.ones(len(self.t))
        self.fd_mean = None
        if fd_xp:
            x = pd.read_csv(fd_xp).sort_values("jd")
            fh = tr[["transit_id"]].merge(x[["transit_id", "f_hot"]], on="transit_id", how="left").f_hot.values
            fh = np.where(np.isfinite(fh), fh, np.interp(self.t, x.jd.values, x.f_hot.values))
            fd = 1 - fh
            self.fd_mean = float(fd.mean())
            self.scale = (fd - mu) / (self.fd_mean - mu)
            self.fh, self.fh_mean = fh, float(fh.mean())
        # free lever arm: alpha_k = alpha * (1 - lam f_hot,k) / (1 - lam <f_hot>), with lam = (lever arm of the hot
        # light) / a_giant; lam = 1 / (1 - mu) reproduces the fixed scaling above (all hot light at the WD)
        self.free_lambda = free_lambda
        if free_lambda and not fd_xp:
            raise SystemExit("--free-lambda needs --fd-xp")
        # chromatic terms: delta nu_eff(t) x colour_factor_al, polynomial in time or one value per year
        if chrom >= 0 or chrom_year:
            cf = colour_factor(tr)
            if chrom_year:
                yr = np.floor(2000 + (self.t - 2451544.5) / 365.25).astype(int)
                yr = np.minimum(yr, 2019)          # 3 transits in Jan 2020 go with 2019
                cols = [cf * (yr == y) for y in np.unique(yr)]
            else:
                cols = [cf * tau ** k for k in range(chrom + 1)]
            self.X5 = np.column_stack([self.X5, *cols])
        # Gaia field of view of each transit (bit 15 of transit_id: 0 preceding, 1 following)
        self.fov = ((tr.transit_id.values.astype(np.int64) >> 15) & 1).astype(bool)
        # XP-predicted chromatic shift with Gaia's colour factor and unit scale: the published abscissa is off by
        # cf_k (nu_used - nu_true,k); nu_true,k from the epoch XP decomposition (nu_eff_from_xp.py). Without --xp-zero
        # only the variation about the mean is applied and the constant is left to free chromatic terms (--chrom 0+);
        # with --xp-zero the full shift is applied, no free colour parameter (the within-transit CCD slopes,
        # ccd_chromatic.py, confirm Gaia's scale: zero point 0.030). Transits without an XP epoch are interpolated.
        self.chrom_xp = chrom_xp
        if chrom_xp:
            x = pd.read_csv(chrom_xp).sort_values("jd")
            nu = tr[["transit_id"]].merge(x[["transit_id", "nu_xp"]], on="transit_id", how="left").nu_xp.to_numpy(copy=True)
            miss = ~np.isfinite(nu)
            nu[miss] = np.interp(self.t[miss], x.jd.values, x.nu_xp.values)
            self.n_xp_interp = int(miss.sum())
            if xp_zero is None:
                self.w = self.w - colour_factor(tr, True) * (nu.mean() - nu)   # remove the fixed cf_k (<nu> - nu_k)
            else:                                                              # full level: nu_true = nu_XP - zero point
                self.w = self.w - colour_factor(tr, True) * (NU_USED - (nu - xp_zero))
        # along-scan offset and smooth drift for each field of view, independent of scan direction and colour:
        # (P, F) x (1, tau, ..., tau^N); replaces --fov-offset
        if al_drift >= 0:
            P_, F_ = (~self.fov).astype(float), self.fov.astype(float)
            self.X5 = np.column_stack([self.X5] + [v * tau ** k for k in range(al_drift + 1) for v in (P_, F_)])
        # basic-angle-type drift: a constant offset per field of view plus a drift of their difference,
        # (P, F, (P - F) tau, ..., (P - F) tau^N); replaces --fov-offset
        if ba_drift > 0:
            P_, F_ = (~self.fov).astype(float), self.fov.astype(float)
            self.X5 = np.column_stack([self.X5, P_, F_] + [(P_ - F_) * tau ** k for k in range(1, ba_drift + 1)])
        if chrom_phase:
            # phase-locked chromatic error: delta nu_eff varying with orbital phase (needs a fixed period)
            if not fix_P:
                raise SystemExit("--chrom-phase needs --fix-P")
            cf = colour_factor(tr)
            M = 2 * np.pi * (self.t - T_REF) / fix_P
            cols = [f(h * M) * cf for h in range(1, chrom_phase + 1) for f in (np.cos, np.sin)]
            self.X5 = np.column_stack([self.X5, *cols])
        if fov_offset:            # constant along-scan offset of the following FoV relative to the preceding one
            self.X5 = np.column_stack([self.X5, self.fov.astype(float)])
        self.fov_floors = fov_floors
        self.rt, self.rv, self.re = rvd.jd.values, rvd.v.values, rvd.e.values
        self.rset = rvd.set.values.astype(int)
        self.nsets = nsets
        self.fix_P = fix_P
        self.P_range = P_range        # flat prior on a free period [d]; the default brackets T CrB's 227.5 d
        # parameter vector
        self.names = ["alpha", "cosi", "Omega", "omega", "P", "K", "lns_ast", "lns_rv"] + \
                     [f"gamma{j}" for j in range(nsets)] + [f"lns_rv{j}" for j in range(1, nsets)]
        if fix_P:
            self.names.remove("P")
        if fov_floors:            # separate noise floor for the following FoV (lns_ast is then the preceding FoV's)
            self.names.insert(self.names.index("lns_ast") + 1, "lns_ast1")
        if free_lambda:
            self.names.insert(1, "lam")

    def unpack(self, p):
        d = dict(zip(self.names, p))
        if self.fix_P:
            d["P"] = self.fix_P
        return d

    def orbit_w(self, d):
        M = 2 * np.pi * (self.t - T_REF) / d["P"]
        i = np.degrees(np.arccos(d["cosi"]))
        A, B, F, G = campbell_to_thiele_innes(d["alpha"], i, d["Omega"], d["omega"])
        X, Y = np.cos(M), np.sin(M)
        scale = (1 - d["lam"] * self.fh) / (1 - d["lam"] * self.fh_mean) if self.free_lambda else self.scale
        return scale * ((B * X + G * Y) * self.sp + (A * X + F * Y) * self.cp)

    def rv_model(self, d):
        M = 2 * np.pi * (self.rt - T_REF) / d["P"]
        gam = np.array([d[f"gamma{j}"] for j in range(self.nsets)])[self.rset]
        return gam + d["K"] * np.cos(np.radians(d["omega"]) + M)

    def rv_sig(self, d):
        s = np.full(len(self.rt), np.exp(d["lns_rv"]))
        for j in range(1, self.nsets):
            s[self.rset == j] = np.exp(d[f"lns_rv{j}"])
        return np.sqrt(self.re ** 2 + s ** 2)

    def lin5(self, d, y=None):
        """WLS of the 5 linear astrometric parameters on w - orbit; returns coef, cov, chi2, logdet."""
        s2 = self.sig ** 2 + self.floor2(d)
        y = self.w - self.orbit_w(d) if y is None else y
        Wx = self.X5 / s2[:, None]
        Cinv = self.X5.T @ Wx
        c = np.linalg.solve(Cinv, Wx.T @ y)
        r = y - self.X5 @ c
        return c, np.linalg.inv(Cinv), float(r @ (r / s2)), np.sum(np.log(s2)), np.linalg.slogdet(Cinv)[1]

    def floor2(self, d):
        """Squared per-transit noise floor (one value, or one per field of view)."""
        if self.fov_floors:
            return np.where(self.fov, np.exp(2 * d["lns_ast1"]), np.exp(2 * d["lns_ast"]))
        return np.exp(2 * d["lns_ast"])

    def logp(self, p):
        d = self.unpack(p)
        if self.fov_floors and not -12 < d["lns_ast1"] < 1:
            return -np.inf
        # lam > 3.3 would flip the orbit's sign at f_hot = 0.3; the lower bound (-4) lies far outside the posterior
        if self.free_lambda and not -4.0 < d["lam"] < 3.3:
            return -np.inf
        if not (0 < d["alpha"] < 5 and -1 < d["cosi"] < 1
                and 0 < d["K"] < 60 and -12 < d["lns_ast"] < 1 and all(-8 < d[k] < 2.5 for k in d if k.startswith("lns_rv"))):
            return -np.inf
        if not self.fix_P and not (self.P_range[0] < d["P"] < self.P_range[1]):
            return -np.inf
        _, _, chi2a, lds, ldC = self.lin5(d)
        la = -0.5 * (chi2a + lds + ldC)          # 5 linear parameters marginalised (flat priors)
        sv = self.rv_sig(d)
        rr = (self.rv - self.rv_model(d)) / sv
        lr = -0.5 * (rr @ rr) - np.sum(np.log(sv))
        return la + lr

    def start(self):
        d = {"alpha": 0.40, "cosi": np.cos(np.radians(61)), "Omega": 173.0, "omega": 0.0, "P": 227.55, "K": 24.2,
             "lns_ast": np.log(0.146), "lns_ast1": np.log(0.146), "lns_rv": np.log(0.5), "lam": 1.515}
        for j in range(self.nsets):
            d[f"gamma{j}"] = -28.0
        for j in range(1, self.nsets):
            d[f"lns_rv{j}"] = np.log(0.5)
        return np.array([d[k] for k in self.names])


def exclude(tr, ids):
    """Drop transits by transit_id (data-quality exclusions; see --exclude-transits)."""
    if not ids:
        return tr
    ids = {int(x) for x in ids}
    return tr[~tr.transit_id.isin(ids)].reset_index(drop=True)


def model_from_json(js: dict, tr, rvd) -> "Model":
    """Rebuild the Model of a saved fit (results/joint_<tag>.json) with all of its options."""
    tr = exclude(tr, js.get("exclude_transits"))
    return Model(tr, rvd, 1, fix_P=js["fix_P"], chrom=js.get("chrom", -1), chrom_year=js.get("chrom_year", False),
                 fd_xp=js.get("fd_xp"), mu=js.get("mu", 0.34), chrom_phase=js.get("chrom_phase", 0),
                 fov_offset=js.get("fov_offset", False), fov_floors=js.get("fov_floors", False),
                 free_lambda=js.get("free_lambda", False), chrom_xp=js.get("chrom_xp"), xp_zero=js.get("xp_zero"),
                 al_drift=js.get("al_drift", -1), ba_drift=js.get("ba_drift", 0))


def best_fit(m: Model):
    p0 = m.start()
    best = None
    # omega from the RVs alone is unambiguous; scan Omega and i over the sky-plane degeneracies
    for O in (173.0, 353.0):
        for ci in (np.cos(np.radians(61)), -np.cos(np.radians(61))):
            for om in np.arange(0, 360, 45.0):
                q = p0.copy()
                q[m.names.index("Omega")], q[m.names.index("cosi")], q[m.names.index("omega")] = O, ci, om
                f = lambda p: -m.logp(p) if np.isfinite(m.logp(p)) else 1e30
                r = minimize(f, q, method="Nelder-Mead", options={"maxiter": 40000, "maxfev": 40000,
                                                                  "xatol": 1e-7, "fatol": 1e-7})
                r = minimize(f, r.x, method="Nelder-Mead", options={"maxiter": 40000, "xatol": 1e-8, "fatol": 1e-8})
                if best is None or r.fun < best.fun:
                    best = r
    return best


def derived(m: Model, chain):
    """Physical quantities per posterior sample."""
    out = {}
    D = [m.unpack(p) for p in chain]
    alpha = np.array([d["alpha"] for d in D])
    i = np.degrees(np.arccos([d["cosi"] for d in D]))
    P = np.array([d["P"] for d in D])
    K = np.array([d["K"] for d in D])
    # the 5 linear parameters were marginalised: draw parallax from its conditional posterior per sample
    rng = np.random.default_rng(7)
    plx = np.array([(lambda r: rng.normal(r[0][4], np.sqrt(r[1][4, 4])))(m.lin5(d)) for d in D])
    sini = np.sin(np.radians(i))
    a1sini = K * P * 86400 / (2 * np.pi) / AU_KM                 # giant's a sin i [AU]
    a_g = a1sini / sini                                           # giant's orbit [AU]
    a_ph = alpha / plx                                            # photocentre orbit [AU]
    fm = (K * 1.0) ** 3 * (P * 86400) / (2 * np.pi * 6.6743e-20 * 1.98847e30)   # M_sun
    out.update(alpha_mas=alpha, i_deg=i, Omega_deg=wrap_deg(np.array([d["Omega"] for d in D])),
               omega_deg=wrap_deg(np.array([d["omega"] for d in D])), P_d=P, K_kms=K, plx_mas=plx,
               a1sini_AU=a1sini, a_giant_AU=a_g, a_phot_AU=a_ph, ratio_phot_giant=a_ph / a_g,
               dA_AU=a_g - a_ph, f_m=fm, f_over_sin3i=fm / sini ** 3,
               s_ast_mas=np.exp([d["lns_ast"] for d in D]), s_rv_kms=np.exp([d["lns_rv"] for d in D]),
               gamma_gaia=np.array([d["gamma0"] for d in D]))
    if m.fov_floors:
        out["s_ast1_mas"] = np.exp([d["lns_ast1"] for d in D])
    if m.free_lambda:
        out["lam"] = np.array([d["lam"] for d in D])
    # epoch of maximum giant velocity nearest Hinkle's T0 (omega + M = 0)
    om = np.radians(out["omega_deg"])
    t0 = T_REF - om / (2 * np.pi) * P
    n = np.round((2455427.51 - t0) / P)
    out["T_maxvel_HJD"] = t0 + n * P
    return out


def wrap_deg(x):
    """Angles in degrees, unwrapped about their circular mean (so a posterior near 0/360 is not split)."""
    c = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(x))))) % 360
    return (x - c + 180) % 360 + c - 180


def pc(x):
    q = np.percentile(x, [16, 50, 84])
    return [float(q[1]), float(q[2] - q[1]), float(q[1] - q[0])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lit-rv")
    ap.add_argument("--fix-P", type=float)
    ap.add_argument("--nsteps", type=int, default=6000)
    ap.add_argument("--tag", default="gaia_only")
    ap.add_argument("--chrom", type=int, default=-1, help="order of the chromatic polynomial in time (-1: none)")
    ap.add_argument("--chrom-year", action="store_true", help="one chromatic offset per calendar year")
    ap.add_argument("--chrom-phase", type=int, default=0, help="orbital harmonics of a phase-locked chromatic term")
    ap.add_argument("--fov-offset", action="store_true", help="along-scan offset of the following field of view")
    ap.add_argument("--fov-floors", action="store_true", help="separate noise floor for each field of view")
    ap.add_argument("--fd-xp", help="CSV from xp_hotfrac.py: per-transit hot fraction scales the photocentre orbit")
    ap.add_argument("--mu", type=float, default=0.34, help="M_giant / M_total for the --fd-xp scaling")
    ap.add_argument("--chrom-xp", help="CSV from nu_eff_from_xp.py: apply the XP-predicted chromatic shift (unit scale)")
    ap.add_argument("--xp-zero", type=float, help="with --chrom-xp: apply the full XP shift, nu_true = nu_XP - this "
                    "zero point (0.030 puts the synthetic values on Gaia's scale); default: variation only")
    ap.add_argument("--al-drift", type=int, default=-1, help="order of a per-FoV along-scan offset polynomial in time")
    ap.add_argument("--ba-drift", type=int, default=0, help="per-FoV offsets plus a polynomial (this order) drift of "
                    "the FoV difference (basic-angle type)")
    ap.add_argument("--free-lambda", action="store_true",
                    help="fit the response of the photocentre orbit to f_hot (lever arm / a_giant) instead of fixing it")
    ap.add_argument("--exclude-transits", default="", help="comma-separated transit_ids to exclude in addition to "
                    "EXCLUDE_TRANSITS")
    ap.add_argument("--keep-all-transits", action="store_true", help="do not apply EXCLUDE_TRANSITS (reproduces the "
                    "fits made before 15 Dec 2026)")
    a = ap.parse_args()
    excl = [int(x) for x in a.exclude_transits.split(",") if x.strip()]
    tr, rvd, sets = load(a.lit_rv, keep_all=a.keep_all_transits)
    tr = exclude(tr, excl)
    excl = sorted(set(excl) | (set() if a.keep_all_transits else set(EXCLUDE_TRANSITS)))
    m = Model(tr, rvd, len(sets), a.fix_P, a.chrom, a.chrom_year, a.fd_xp, a.mu, a.chrom_phase,
              a.fov_offset, a.fov_floors, free_lambda=a.free_lambda, chrom_xp=a.chrom_xp,
              xp_zero=a.xp_zero, al_drift=a.al_drift, ba_drift=a.ba_drift)
    bf = best_fit(m)
    d = m.unpack(bf.x)
    print("best fit:", {k: round(float(v), 4) for k, v in d.items()}, "-logp", round(bf.fun, 2))
    ndim, nw = len(bf.x), 48
    rng = np.random.default_rng(42)
    scale = np.where(np.array(m.names) == "P", 0.05, 1e-3)
    p0 = bf.x + scale * rng.standard_normal((nw, ndim))
    sampler = emcee.EnsembleSampler(nw, ndim, m.logp)
    sampler.run_mcmc(p0, a.nsteps, progress=False)
    try:
        tau = sampler.get_autocorr_time(tol=0)
    except Exception:
        tau = np.full(ndim, np.nan)
    burn = a.nsteps // 3
    chain = sampler.get_chain(discard=burn, thin=10, flat=True)
    dv = derived(m, chain)
    cl = m.lin5(d)
    chrom_coef = [[float(x), float(np.sqrt(cl[1][j, j]))] for j, x in enumerate(cl[0]) if j >= 5]
    summary = {"tag": a.tag, "free_lambda": a.free_lambda, "fov_offset": a.fov_offset, "fov_floors": a.fov_floors, "chrom_phase": a.chrom_phase, "fd_xp": a.fd_xp, "mu": a.mu, "fd_mean": m.fd_mean, "chrom": a.chrom, "chrom_year": a.chrom_year, "chrom_xp": a.chrom_xp, "xp_zero": a.xp_zero, "al_drift": a.al_drift, "ba_drift": a.ba_drift, "exclude_transits": excl, "logp_best": float(-bf.fun), "chrom_coef_bestfit": chrom_coef, "rv_sets": sets, "n_rv": int(len(rvd)), "n_ast": int(len(tr)),
               "fix_P": a.fix_P, "autocorr": dict(zip(m.names, map(float, tau))), "nsteps": a.nsteps,
               "acceptance": float(np.mean(sampler.acceptance_fraction)),
               "best_fit": {k: float(v) for k, v in d.items()},
               "posterior": {k: pc(v) for k, v in dv.items()},
               "posterior_params": {k: pc(chain[:, j]) for j, k in enumerate(m.names)}}
    out = HERE / "results"
    out.mkdir(exist_ok=True)
    (out / f"joint_{a.tag}.json").write_text(json.dumps(summary, indent=1))
    np.save(out / f"chain_{a.tag}.npy", chain)
    pd.DataFrame(dv).to_parquet(out / f"derived_{a.tag}.parquet")
    for k, v in summary["posterior"].items():
        print(f"{k:18s} {v[0]:12.5g} +{v[1]:.3g} -{v[2]:.3g}")
    print("autocorr:", {k: round(v, 1) for k, v in summary["autocorr"].items()}, "acc", round(summary["acceptance"], 2))


if __name__ == "__main__":
    main()
