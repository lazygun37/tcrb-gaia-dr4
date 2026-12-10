"""Linear fits to along-scan abscissae: ② orbits at a known period, accelerations, ③ VIM.

Abscissa of transit k (scan angle psi, sp = sin psi, cp = cos psi, tau in years from t_ref):

  w = dra* sp + ddec cp + tau (pmra* sp + pmdec cp) + plx pf                  5p
    + tau^2/2 (gra sp + gdec cp) [+ tau^3/6 (...)]                             acc7 [acc9]
    + s_k [ (B x + G y) sp + (A x + F y) cp ]                                  orbit (Thiele-Innes)
    + (Fq_k - 1) (Dra* sp + Ddec cp)                                           VIM
  x = cos E - e, y = sqrt(1-e^2) sin E at known P, e, T_peri (T_peri gridded if unknown and e >= 0.05)
  Fq = F_ref/F = 10^(0.4 (G - G_ref))  (from the epoch photometry of the same transit)
  s_k = 1                                       orb       (constant amplitude)
        free second set of TI terms x Fq       orb_flux  (as in compact_binary_wobble/wobble.py)
        (min(f_d Fq, 1) - mu)/(f_d - mu)       orb_phys  (literature f_d, mu = M_don/M_tot)

Everything is linear -> weighted least squares. Significance of each nested model against 5p:
  dchi2 (formal errors), S/N = sqrt(dchi2 / max(1, chi2_nu of the larger model)), F-test p-value.
"""
from __future__ import annotations

import datetime as dt
import logging

import numpy as np
from scipy import stats

log = logging.getLogger("dr4triples")


def kepler_E(M, e, n_iter=40):
    M = np.mod(M, 2 * np.pi)
    E = M + e * np.sin(M) if e < 0.8 else np.full_like(M, np.pi)
    for _ in range(n_iter):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def date_to_jd(s: str) -> float:
    d = dt.date.fromisoformat(str(s).strip())
    return 2451544.5 + (d - dt.date(2000, 1, 1)).days


def orbit_xy(jd, P, e, tperi_jd):
    E = kepler_E(2 * np.pi * (jd - tperi_jd) / P, e)
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)


def thiele_innes_to_campbell(A, B, F, G):
    """(alpha, i[deg], Omega[deg], omega[deg]) from Thiele-Innes constants (Halbwachs+23, App. A)."""
    u = (A * A + B * B + F * F + G * G) / 2
    v = A * G - B * F
    alpha = np.sqrt(u + np.sqrt(np.maximum((u + v) * (u - v), 0)))
    wpO = np.arctan2(B - F, A + G)
    wmO = np.arctan2(-B - F, A - G)
    w = (wpO + wmO) / 2
    O = (wpO - wmO) / 2
    flip = O < 0
    O = np.where(flip, O + np.pi, O)
    w = np.where(flip, w + np.pi, w)
    d1 = np.abs((A + G) * np.cos(wmO))
    d2 = np.abs((F - B) * np.sin(wmO))
    with np.errstate(divide="ignore", invalid="ignore"):
        i1 = 2 * np.arctan(np.sqrt(np.abs((A - G) * np.cos(wpO)) / d1))
        i2 = 2 * np.arctan(np.sqrt(np.abs((B + F) * np.sin(wpO)) / d2))
    inc = np.where(d1 >= d2, i1, i2)
    return alpha, np.degrees(inc), np.degrees(O) % 180, np.degrees(w) % 360


def campbell_to_thiele_innes(alpha, i_deg, O_deg, w_deg):
    i, O, w = np.radians([i_deg, O_deg, w_deg])
    A = alpha * (np.cos(w) * np.cos(O) - np.sin(w) * np.sin(O) * np.cos(i))
    B = alpha * (np.cos(w) * np.sin(O) + np.sin(w) * np.cos(O) * np.cos(i))
    F = alpha * (-np.sin(w) * np.cos(O) - np.cos(w) * np.sin(O) * np.cos(i))
    G = alpha * (-np.sin(w) * np.sin(O) + np.cos(w) * np.cos(O) * np.cos(i))
    return A, B, F, G


# ----------------------------------------------------------------------------------- the fitter
def remove_ellipsoidal(jd, G, P, clip_mag=0.3):
    """G minus the harmonics at P and P/2 (giant donors), fitted with a linear trend to the
    non-outburst transits (within clip_mag of the faint-end median). Returns (G_noell, amplitude)."""
    ok = np.isfinite(G)
    if ok.sum() < 12:
        return G, 0.0
    ref = np.nanpercentile(G, 75)
    q = ok & (G > ref - clip_mag)
    ph = 2 * np.pi * (jd - jd.min()) / P
    H = np.column_stack([np.cos(ph), np.sin(ph), np.cos(2 * ph), np.sin(2 * ph)])
    X0 = np.column_stack([np.ones_like(jd), (jd - jd.mean()) / 365.25])
    X = np.column_stack([X0, H])
    c, *_ = np.linalg.lstsq(X[q], G[q], rcond=None)
    c0, *_ = np.linalg.lstsq(X0[q], G[q], rcond=None)
    r1 = G[q] - X[q] @ c
    r0 = G[q] - X0[q] @ c0
    nu = q.sum() - X.shape[1]
    Fstat = ((r0 @ r0 - r1 @ r1) / 4) / (r1 @ r1 / nu) if nu > 0 else 0.0
    if stats.f.sf(Fstat, 4, nu) > 1e-3:  # not significant: flickering, not ellipsoidal; leave G alone
        return G, 0.0
    ell = H @ c[2:]
    return np.where(ok, G - ell, G), float(np.ptp(ell))


class Data:
    def __init__(self, tr, t_ref_jd, G_ref=None, P_ell=None):
        self.jd = tr["jd"].values.astype(float)
        self.w = tr["w"].values.astype(float)
        sig = tr["sig"].values.astype(float)
        self.unit_weights = not np.all(np.isfinite(sig) & (sig > 0))
        self.sig = np.ones_like(self.w) if self.unit_weights else sig
        self.sig_formal = self.sig.copy()
        self.psi = tr["psi"].values.astype(float)
        self.pf = tr["pf"].values.astype(float)
        self.sp, self.cp = np.sin(self.psi), np.cos(self.psi)
        self.tau = (self.jd - t_ref_jd) / 365.25
        self.G = tr["G"].values.astype(float) if "G" in tr else np.full(len(self.w), np.nan)
        self.has_phot = np.isfinite(self.G).sum() >= 0.5 * len(self.G) and np.nanstd(self.G) > 0
        if self.has_phot:
            self.G_ref = float(G_ref) if G_ref is not None and np.isfinite(G_ref) else float(np.nanmedian(self.G))
            Gf = np.where(np.isfinite(self.G), self.G, self.G_ref)
            self.Fq = 10 ** (0.4 * (Gf - self.G_ref))
        else:
            self.G_ref = np.nan
            self.Fq = np.ones_like(self.w)
        # the donor fraction f_d must not follow the donor's own ellipsoidal variation: the physical
        # orbit model uses G with it removed; VIM uses the total flux (any variability displaces a blend)
        self.ell_amp = 0.0
        self.Fq_noell = self.Fq
        if self.has_phot and P_ell:
            Gn, self.ell_amp = remove_ellipsoidal(self.jd, self.G, float(P_ell))
            Gn = np.where(np.isfinite(Gn), Gn, self.G_ref)
            self.Fq_noell = 10 ** (0.4 * (Gn - self.G_ref))
        self.n = len(self.w)

    def proj(self, a, b):
        return np.column_stack([a * self.sp, a * self.cp, b * self.sp, b * self.cp]) if b is not None \
            else np.column_stack([a * self.sp, a * self.cp])

    def base(self):
        return np.column_stack([self.sp, self.cp, self.tau * self.sp, self.tau * self.cp, self.pf])

    def acc(self, order):
        cols = [self.proj(self.tau ** 2 / 2, None)]
        if order >= 3:
            cols.append(self.proj(self.tau ** 3 / 6, None))
        return np.hstack(cols)

    def orbit(self, P, e, tperi_jd, scale=None):
        x, y = orbit_xy(self.jd, P, e, tperi_jd)
        s = np.ones_like(x) if scale is None else scale
        # columns -> coefficients (B, A, G, F)
        return np.column_stack([s * x * self.sp, s * x * self.cp, s * y * self.sp, s * y * self.cp])

    def vim(self):
        return self.proj(self.Fq - 1, None)


def wls(X, y, sig, mask=None):
    m = np.ones(len(y), bool) if mask is None else mask
    w = 1 / sig[m]
    Xw, yw = X[m] * w[:, None], y[m] * w
    coef, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    r = yw - Xw @ coef
    chi2 = float(r @ r)
    try:
        cov = np.linalg.inv(Xw.T @ Xw)
    except np.linalg.LinAlgError:
        cov = np.linalg.pinv(Xw.T @ Xw)
    return coef, cov, chi2, int(m.sum() - X.shape[1])


def compare(base, big):
    """Nested-model significance of `big` over `base` (dicts from fit_models)."""
    dchi2 = base["chi2"] - big["chi2"]
    dk = big["k"] - base["k"]
    nu = big["dof"]
    s2 = max(1.0, big["chi2"] / nu) if nu > 0 else 1.0
    F = (dchi2 / dk) / (big["chi2"] / nu) if nu > 0 and big["chi2"] > 0 else np.nan
    # snr: sqrt(dchi2); averages ~sqrt(dk) with no signal. snr_db: sqrt(dchi2 - dk), comparable with the
    # noise-free predictions of compact_binary_wobble (E[dchi2] = S/N^2 + dk)
    return {"dchi2": dchi2, "dk": dk, "snr": float(np.sqrt(max(dchi2, 0) / s2)),
            "snr_db": float(np.sqrt(max(dchi2 / s2 - dk, 0))),
            "F": F, "p_F": float(stats.f.sf(F, dk, nu)) if np.isfinite(F) else np.nan}


def fit_jitter(X, y, sig, mask) -> float:
    """Per-transit noise floor s [same units as y]: errors sqrt(sig^2 + s^2) give chi2/nu = 1 for model X."""
    from scipy.optimize import brentq

    def excess(s):
        se = np.sqrt(sig ** 2 + s ** 2)
        _, _, chi2, dof = wls(X, y, se, mask)
        return chi2 / dof - 1.0

    if excess(0.0) <= 0:
        return 0.0
    hi = max(3 * np.std(y[mask]), 10 * np.median(sig))
    while excess(hi) > 0:
        hi *= 2
    return float(brentq(excess, 0.0, hi, xtol=1e-6))


def fit_models(d: Data, orb: dict | None, clip=6.0, tperi_grid=72, noise_floor=True):
    """Fit the nested models. orb: dict(P, e, tperi_jd or None, f_d, mu) or None.

    noise_floor: add a per-transit jitter s in quadrature to the formal errors, fitted so that the most
    complete model has chi2/nu = 1, and use the same errors for every model (fair nested comparisons)."""
    X0 = d.base()
    blocks = {"5p": [X0], "acc7": [X0, d.acc(2)], "acc9": [X0, d.acc(3)]}
    notes = []
    tp = None
    if orb is not None:
        P, e = orb["P"], orb["e"] or 0.0
        tp = orb.get("tperi_jd")
        if tp is None:
            if e < 0.05:
                tp, e = d.jd.min(), 0.0  # circular: any reference epoch; TI absorbs the phase
                notes.append("circular orbit assumed (e < 0.05, no T_peri)")
            else:  # profile over T_peri
                grid = d.jd.min() + P * np.arange(tperi_grid) / tperi_grid
                chi = [wls(np.hstack([X0, d.orbit(P, e, g)]), d.w, d.sig)[2] for g in grid]
                tp = float(grid[int(np.argmin(chi))])
                notes.append(f"T_peri fitted on a {tperi_grid}-point grid (adds trials)")
        orb = dict(orb, e=e, tperi_jd=tp)
        Oc = d.orbit(P, e, tp)
        blocks["orb"] = [X0, Oc]
        blocks["orb+acc7"] = [X0, d.acc(2), Oc]
        if d.has_phot:
            blocks["orb_flux"] = [X0, Oc, Oc * d.Fq[:, None]]
            if orb.get("phys", True) and orb.get("f_d") is not None and orb.get("mu") is not None:
                f, mu = orb["f_d"], orb["mu"]
                s = (np.minimum(f * d.Fq_noell, 1.0) - mu) / (f - mu)
                blocks["orb_phys"] = [X0, d.orbit(P, e, tp, s)]
                if d.ell_amp:
                    notes.append(f"ellipsoidal term ({d.ell_amp:.3f} mag peak-to-peak) removed from G for orb_phys")
    if d.has_phot:
        blocks["vim"] = [X0, d.vim()]
        if orb is not None:
            ok = "orb_phys" if "orb_phys" in blocks else "orb"
            blocks["full"] = [*blocks[ok], d.vim()]
            blocks["full+acc7"] = [*blocks[ok], d.acc(2), d.vim()]
    X = {k: np.hstack(v) for k, v in blocks.items()}

    # outlier clip on the largest model, then keep the mask for all models
    big = max(X, key=lambda k: X[k].shape[1])
    mask = np.ones(d.n, bool)
    jit = 0.0
    d.sig = d.sig_formal.copy()
    if noise_floor and not d.unit_weights:
        jit = fit_jitter(X[big], d.w, d.sig_formal, mask)
        d.sig = np.sqrt(d.sig_formal ** 2 + jit ** 2)
    if clip and clip > 0:
        for _ in range(3):
            coef, _, chi2, dof = wls(X[big], d.w, d.sig, mask)
            r = (d.w - X[big] @ coef) / d.sig
            s = 1.4826 * np.median(np.abs(r[mask] - np.median(r[mask])))
            new = np.abs(r) < clip * max(s, 1e-12)
            if new.sum() == mask.sum() or new.sum() < X[big].shape[1] + 5:
                break
            mask = new
    if noise_floor and not d.unit_weights and (~mask).any():  # refit the floor without the clipped transits
        jit = fit_jitter(X[big], d.w, d.sig_formal, mask)
        d.sig = np.sqrt(d.sig_formal ** 2 + jit ** 2)
    if jit:
        notes.append(f"noise floor {jit:.4f} mas per transit added in quadrature (median formal error "
                     f"{np.median(d.sig_formal):.4f} mas), fitted so that `{big}` has χ²/ν = 1")
    res = {}
    for k, Xk in X.items():
        coef, cov, chi2, dof = wls(Xk, d.w, d.sig, mask)
        res[k] = {"coef": coef, "cov": cov, "chi2": chi2, "dof": dof, "k": Xk.shape[1],
                  "chi2_nu": chi2 / dof if dof > 0 else np.nan}
    out = {"models": res, "mask": mask, "n": int(mask.sum()), "n_clipped": int((~mask).sum()),
           "jitter_mas": jit, "jitter_model": big, "sig_formal_median": float(np.median(d.sig_formal)),
           "orbit": orb, "notes": notes, "X": X, "G_ref": d.G_ref, "unit_weights": d.unit_weights}
    tests = {}
    for k in res:
        if k != "5p":
            tests[f"{k} vs 5p"] = compare(res["5p"], res[k])
    if "full" in res:
        okey = "orb_phys" if "orb_phys" in res else "orb"
        tests["vim given orbit"] = compare(res[okey], res["full"])
        tests["orbit given vim"] = compare(res["vim"], res["full"])
    if "orb_flux" in res:
        tests["flux term given const orbit"] = compare(res["orb"], res["orb_flux"])
    if "orb+acc7" in res:
        tests["orbit given acc7"] = compare(res["acc7"], res["orb+acc7"])
    out["tests"] = tests
    out["derived"] = derived(res, orb, d)
    return out


def _ti_summary(coef, cov, i0, nmc=4000, seed=2):
    """Campbell elements with MC errors from TI coefficients at columns i0..i0+3 = (B, A, G, F)."""
    rng = np.random.default_rng(seed)
    mu = coef[i0:i0 + 4]
    C = cov[i0:i0 + 4, i0:i0 + 4]
    draws = rng.multivariate_normal(mu, C, size=nmc)
    B, A, G, F = draws.T
    a, i, O, w = thiele_innes_to_campbell(A, B, F, G)
    a0, i0_, O0, w0 = thiele_innes_to_campbell(mu[1], mu[0], mu[3], mu[2])
    pc = lambda v: [float(x) for x in np.percentile(v, [16, 50, 84])]
    return {"alpha_mas": float(a0), "alpha_mas_pc": pc(a), "i_deg": float(i0_), "i_deg_pc": pc(i),
            "Omega_deg": float(O0), "omega_deg": float(w0), "TI_BAGF_mas": [float(x) for x in mu]}


def derived(res, orb, d):
    out = {}
    for k in ("orb", "orb_phys", "orb+acc7", "full"):
        if k in res:
            i0 = 5 + (2 if k == "orb+acc7" else 0)
            out[k] = _ti_summary(res[k]["coef"], res[k]["cov"] * max(1, res[k]["chi2_nu"]), i0)
    for k in ("vim", "full", "full+acc7"):
        if k in res:
            c, C = res[k]["coef"][-2:], res[k]["cov"][-2:, -2:] * max(1, res[k]["chi2_nu"])
            D = float(np.hypot(*c))
            sD = float(np.sqrt(c @ C @ c) / D) if D > 0 else np.nan
            out[f"D_{k}"] = {"Dra_mas": float(c[0]), "Ddec_mas": float(c[1]), "D_mas": D, "D_err_mas": sD,
                             "PA_deg": float(np.degrees(np.arctan2(c[0], c[1])) % 360),
                             "chi2_D": float(c @ np.linalg.solve(C, c))}
    for k in ("acc7", "acc9"):
        c, C = res[k]["coef"][5:7], res[k]["cov"][5:7, 5:7] * max(1, res[k]["chi2_nu"])
        out[k] = {"g_ra": float(c[0]), "g_dec": float(c[1]), "g_tot_mas_yr2": float(np.hypot(*c)),
                  "chi2_g": float(c @ np.linalg.solve(C, c))}
    c, C = res["5p"]["coef"], res["5p"]["cov"] * max(1, res["5p"]["chi2_nu"])
    out["5p"] = {"plx_corr_mas": float(c[4]), "plx_corr_err": float(np.sqrt(C[4, 4])),
                 "chi2_nu": res["5p"]["chi2_nu"]}
    return out


def period_scan(d: Data, mask, P_true, oversample=5, Pmin=1.0):
    """Circular-orbit S/N over a frequency grid; empirical FAP of the true period."""
    T = d.jd.max() - d.jd.min()
    fmin, fmax = 1 / (1.5 * T), 1 / Pmin
    df = 1 / (oversample * T)
    f = np.arange(fmin, fmax, df)
    if P_true:
        f = np.unique(np.r_[f, 1 / P_true])
    X0 = d.base()
    base = wls(X0, d.w, d.sig, mask)
    w = 1 / d.sig[mask]
    y = d.w[mask] * w
    X0w = X0[mask] * w[:, None]
    # project out the 5p model once, then each trial adds 4 columns
    Q, _ = np.linalg.qr(X0w)
    yr = y - Q @ (Q.T @ y)
    jd, sp, cp = d.jd[mask], d.sp[mask], d.cp[mask]
    snr = np.empty(len(f))
    for j, fj in enumerate(f):
        ph = 2 * np.pi * fj * (jd - jd.min())
        c, s = np.cos(ph), np.sin(ph)
        O = np.column_stack([c * sp, c * cp, s * sp, s * cp]) * w[:, None]
        Or = O - Q @ (Q.T @ O)
        coef, *_ = np.linalg.lstsq(Or, yr, rcond=None)
        r = yr - Or @ coef
        dchi = float(yr @ yr - r @ r)
        nu = len(y) - 9
        snr[j] = np.sqrt(max(dchi, 0) / max(1.0, float(r @ r) / nu))
    out = {"f": f, "snr": snr, "base_chi2_nu": base[2] / base[3]}
    if P_true:
        j0 = int(np.argmin(np.abs(f - 1 / P_true)))
        away = np.abs(f - 1 / P_true) > 3 / T
        out.update(P_true=P_true, snr_true=float(snr[j0]),
                   fap_empirical=float(np.mean(snr[away] >= snr[j0])),
                   P_best=float(1 / f[int(np.argmax(snr))]), snr_best=float(snr.max()))
    return out
