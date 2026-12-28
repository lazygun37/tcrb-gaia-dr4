"""LaTeX table of the baseline joint-fit parameters, next to the DR4 catalogue values (overleaf/tab_params.tex).

The non-linear parameters come from the emcee chain (results/chain_<tag>.npy). The linear ones (position offsets,
proper motions, parallax, chromatic coefficients and FoV offset) were marginalised analytically in the fit; here
they are drawn from their conditional Gaussian posterior for each of a random subset of chain samples, so that
their marginals include the non-linear uncertainties.

    PYTHONPATH=. python tcrb_paper/scripts/tab_params.py [--tag xpfix_badrift5_fdxp_q]
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import joint_fit as J  # noqa: E402
from derived import PLX_BIAS_Z  # noqa: E402

HERE = Path(__file__).resolve().parents[1]


def q(x):
    return np.percentile(x, [16, 50, 84])


def fmt(x, dec, scale=1.0):
    lo, med, hi = q(np.asarray(x) * scale)
    up, dn = hi - med, med - lo
    if abs(up - dn) <= 0.15 * max(up, dn):
        return f"${med:.{dec}f} \\pm {0.5 * (up + dn):.{dec}f}$"
    return f"${med:.{dec}f}^{{+{up:.{dec}f}}}_{{-{dn:.{dec}f}}}$"


def asym1(x):
    """Median with separate upper and lower 1-sigma errors, one decimal (used for i, to match the text)."""
    lo, med, hi = q(np.asarray(x))
    return f"${med:.1f}^{{+{hi - med:.1f}}}_{{-{med - lo:.1f}}}$"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="xpfix_badrift5_fdxp_q")
    ap.add_argument("--nsub", type=int, default=5000)
    a = ap.parse_args()
    js = json.loads((HERE / f"results/joint_{a.tag}.json").read_text())
    chain = np.load(HERE / f"results/chain_{a.tag}.npy")
    dv = pd.read_parquet(HERE / f"results/derived_{a.tag}.parquet")
    tr, rvd, _ = J.load(None)
    m = J.model_from_json(js, tr, rvd)
    rng = np.random.default_rng(3)
    idx = rng.choice(len(chain), min(a.nsub, len(chain)), replace=False)
    lin = np.array([(lambda r: rng.multivariate_normal(r[0], r[1]))(m.lin5(m.unpack(chain[j]))) for j in idx])
    # columns: dra*, ddec, pmra, pmdec, plx, chrom c0..c2, fov offset
    # parallax: the per-sample conditional draws stored with the chain (as in derived.py), so that Table 1 and the
    # text quote the same numbers; proper motions and systematic terms from the draws above
    plx_raw = dv.plx_mas.values
    P = js["fix_P"]
    t_front = dv.T_maxvel_HJD.values - P / 4         # giant in front: a quarter period before maximum recession
    g = pd.read_parquet(HERE / "data/catalogue_scan/GaiaSource.parquet").iloc[0]
    lpv = pd.read_parquet(HERE / "data/catalogue_scan/Variability__VariLongPeriodVariable.parquet").iloc[0]
    f0, ef0 = lpv.model_rv_frequency[0], lpv.model_rv_frequency_error[0]

    rows = []
    # published orbits for comparison (referee's request): Hinkle et al. 2025 (circular RV orbit; masses, i and d from
    # their joint fit with the Gaia DR3 distance), Munari et al. 2025, Planquart et al. 2025 (HERMES only)
    LIT = {"P": (r"$227.549 \pm 0.005$", r"$227.5528 \pm 0.0002$", r"$227.58 \pm 0.03$"),
           "K": (r"$24.09 \pm 0.06$", r"$23.90 \pm 0.05$", r"$23.94 \pm 0.13$"),
           "gamma": (r"$-27.96 \pm 0.04$", r"$-27.75 \pm 0.04$", r"$-28.47 \pm 0.05$"),
           "e": ("0 (fixed)$^k$", "0 (fixed)", r"$0.009 \pm 0.003$"),
           "i": (r"$55.1^{+0.7}_{-0.6}$", "61", "65 (adopted)"),
           "fm": (r"$0.3295 \pm 0.0025$", r"$0.322 \pm 0.002$", r"$0.324 \pm 0.005$"),
           "Mrg": (r"$0.69^{+0.02}_{-0.01}$", "0.93", r"$0.98 \pm 0.31$"),
           "Mwd": (r"$1.37 \pm 0.01$", "1.35", r"$1.32 \pm 0.10$ (adopted)")}
    # conjunction with the giant in front nearest to ours: epochs of maximum velocity minus P/4 (Hinkle, Munari), or
    # the published inferior conjunction (Planquart), moved by whole cycles; errors propagated with their own periods
    n = lambda T, eT, P_, eP, k: rf"${T + k * P_ - 2450000:.2f} \pm {np.hypot(eT, k * eP):.2f}$"  # noqa: E731
    LIT["T"] = (n(2455427.51 - 227.5494 / 4, 0.10, 227.5494, 0.0049, 0), n(2459978.37 - 227.5528 / 4, 0.08, 227.5528, 0.0002, -20),
                n(2455825.44, 0.08, 227.58, 0.03, -2))

    def sec(t):
        """Section heading across the whole table."""
        rows.append(rf"  \multicolumn{{6}}{{l}}{{\textit{{{t}}}}} \\")

    def add(name, ours, cat="--", lit=None):
        """One table row: our value, the DR4 catalogue value and the three literature values (key into LIT)."""
        rows.append("  " + " & ".join([r"\quad " + name, ours, cat, *(LIT[lit] if lit else ("--",) * 3)]) + r" \\")

    gr = json.loads((HERE / "results/giant_radius.json").read_text())["H_all"]
    asym = lambda v: rf"${v[0]:.2f}^{{+{v[1]:.2f}}}_{{-{v[2]:.2f}}}$"  # noqa: E731
    sec("Spectroscopic orbit (giant)")
    add(r"$\porb$ [d]", f"{P} (fixed)$^a$", f"${1 / f0:.2f} \\pm {ef0 / f0 ** 2:.2f}$$^b$", "P")
    add(r"$T_{\rm conj}$ [BJD$-2450000$]$^{c,j}$", fmt(t_front - 2450000, 2), lit="T")
    add(r"$\Krg$ [\kms]", fmt(dv.K_kms, 2), f"${lpv.model_rv_amplitude[0]:.2f} \\pm {lpv.model_rv_amplitude_error[0]:.2f}$$^b$", "K")
    add(r"$\gamma$ [\kms]", fmt(dv.gamma_gaia, 2), f"${lpv.model_rv_mean:.2f} \\pm {lpv.model_rv_mean_error:.2f}$$^b$", "gamma")
    add(r"$e$", "0 (fixed)$^d$", lit="e")
    add(r"$s_\mathrm{RV}$ [\kms]", fmt(dv.s_rv_kms, 2))
    sec("Photocentre orbit")
    add(r"$\alpha$ [mas]$^i$", fmt(dv.alpha_mas, 3))
    if "lam" in dv:
        add(r"$\lambda$ (response to $\fhot$)$^i$", fmt(dv.lam, 2))
    add(r"$i$ [deg]", asym1(dv.i_deg) + r"$^l$", lit="i")
    add(r"$\Omega$ [deg]$^e$", fmt(dv.Omega_deg, 1))
    sec("Astrometric parameters (epoch J2017.5)")
    add(r"$\varpi$ (as fitted) [mas]", fmt(plx_raw, 3), f"${g.parallax:.3f} \\pm {g.parallax_error:.3f}$")
    add(r"$\varpi$ (corrected for $Z$)$^f$ [mas]", fmt(plx_raw - PLX_BIAS_Z, 3),
        f"${g.parallax - PLX_BIAS_Z:.3f} \\pm {g.parallax_error:.3f}$")
    add(r"$\mu_{\alpha^*}$ [mas\,yr$^{-1}$]", fmt(lin[:, 2], 3), f"${g.pmra:.3f} \\pm {g.pmra_error:.3f}$")
    add(r"$\mu_\delta$ [mas\,yr$^{-1}$]", fmt(lin[:, 3], 3), f"${g.pmdec:.3f} \\pm {g.pmdec_error:.3f}$")
    sec("Systematics and noise")
    if js.get("ba_drift", 0) > 0:
        # columns: P offset, F offset, (P - F) x tau^k, k = 1..N (uas)
        add(r"offset$^g$, preceding / following FoV [$\mu$as]",
            f"{fmt(lin[:, 5], 0, 1e3)} / {fmt(lin[:, 6], 0, 1e3)}")
        for k in range(1, js["ba_drift"] + 1):
            unit = r"\,yr$^{-1}$" if k == 1 else rf"\,yr$^{{-{k}}}$"
            add(f"FoV-difference drift $d_{k}$$^g$ [$\\mu$as{unit}]", fmt(lin[:, 6 + k], 1, 1e3))
    elif js.get("al_drift", -1) >= 0:
        # per-FoV along-scan offset and drift, columns (P, F) x (1, tau, tau^2), in uas
        for k, (lab, unit) in enumerate(((r"offset", ""), (r"drift, linear", r"\,yr$^{-1}$"), (r"drift, quadratic", r"\,yr$^{-2}$"))):
            add(f"{lab}$^g$, preceding / following FoV [$\\mu$as{unit}]",
                f"{fmt(lin[:, 5 + 2 * k], 0, 1e3)} / {fmt(lin[:, 6 + 2 * k], 0, 1e3)}")
    else:
        for k, unit in enumerate(("", r"\,yr$^{-1}$", r"\,yr$^{-2}$")):
            add(f"$c_{k}$$^g$ [$10^{{-3}}\\,\\mu$m$^{{-1}}${unit}]", fmt(lin[:, 5 + k], 1, 1e3))
        add(r"FoV offset (following$-$preceding) [mas]", fmt(lin[:, 8], 3))
    add(r"noise floor, preceding / following FoV [mas]", f"{fmt(dv.s_ast_mas, 3)} / {fmt(dv.s_ast1_mas, 3)}",
        f"{g.astrometric_excess_noise:.2f}$^h$")
    sec("Derived")
    add(r"$f(m)$ [\Msun]", fmt(dv.f_m, 4), lit="fm")
    add(r"$f(m)/\sin^3 i$ [\Msun]", fmt(dv.f_over_sin3i, 3))
    add(r"$a_\mathrm{RG}$ [AU]", fmt(dv.a_giant_AU, 3))
    add(r"$\alpha/\varpi$ [AU]", fmt(dv.alpha_mas.values / (plx_raw - PLX_BIAS_Z), 3))
    add(r"$d = 1/\varpi$ [pc]", fmt(1000 / (plx_raw - PLX_BIAS_Z), 0), f"{1000 / (g.parallax - PLX_BIAS_Z):.0f}")

    add(r"$\Mrg$ [\Msun]$^m$", asym(gr["M_RG"]), lit="Mrg")
    add(r"$\Mwd$ [\Msun]$^m$", asym(gr["M_WD"]), lit="Mwd")

    lines = [r"\begin{table*}",
             r"  \caption{Parameters of the baseline joint fit (Section~\ref{sec:astrometry}; medians and 16th--84th",
             r"  percentiles), compared with the corresponding single-star values from the DR4 catalogue and with published",
             r"  orbital solutions: H25: \citet{Hinkle2025}; M25: \citet{Munari2025}; P25: \citet{Planquart2025}.",
             r"  $^a$ \citet{Hinkle2025}. $^b$ Main term of the long-period-variable model of the epoch RVs (amplitude",
             r"  and mean velocity). $^c$ Conjunction with the giant in front of the WD (barycentric, TCB). $^d$ See",
             r"  Section~\ref{sec:rv}. $^e$ Position angle of the ascending node, where the giant recedes. $^f$ DR4",
             r"  parallax bias $Z = -0.056$~mas \citep{Lindegren2026}. $^g$ Along-scan offsets of the two fields of view,",
             r"  $o_{\rm P} + \Delta(\tau)$ and $o_{\rm F} - \Delta(\tau)$, with $\Delta(\tau) = \sum_{k=1}^{5} d_k\tau^k$ and $\tau$ in yr from",
             r"  J2017.5; the chromatic shift is fixed by the XP spectra (Section~\ref{sec:systematics}). $^h$ Astrometric excess noise of the single-star solution.",
             r"  $^i$ Photocentre semi-major axis at the mean hot-light fraction, and its response to changes of the",
             r"  hot-light fraction: $\alpha_k = \alpha\,(1 - \lambda f_{{\rm hot},k})/(1 - \lambda\langle\fhot\rangle)$ (equation~\ref{eq:lambda}).",
             r"  $^j$ For the literature, propagated with the published periods to the cycle closest to our epoch (HJD).",
             r"  $^k$ $e = 0.0072 \pm 0.0026$ if free. $^l$ Statistical; the systematic uncertainty is $\pm 1.5^\circ$",
             r"  (Section~\ref{sec:systematics}). $^m$ With the $H$-band interferometric diameter of the giant and assuming that it",
             r"  fills its Roche lobe (Section~\ref{sec:masses}).}",
             r"  \label{tab:params}",
             r"  \footnotesize\setlength{\tabcolsep}{2pt}\renewcommand{\arraystretch}{1.12}",
             r"  \begin{tabular}{llllll}",
             r"  \hline",
             r"  Parameter & This work & DR4 catalogue & H25 & M25 & P25 \\",
             r"  \hline", *rows, r"  \hline", r"  \end{tabular}", r"\end{table*}", ""]
    out = HERE / "overleaf/tab_params.tex"
    out.write_text("\n".join(lines))
    print("\n".join(rows))
    print("wrote", out)


if __name__ == "__main__":
    main()
