"""LaTeX table for Appendix A: what the Gaia DR4 catalogue itself gives for T CrB.

Reads the T CrB rows saved by catalogue_scan.py (data/catalogue_scan/*.parquet) and writes overleaf/tab_catalogue.tex.

    python tcrb_paper/scripts/tab_catalogue.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
D = HERE / "data/catalogue_scan"


def row(name):
    return pd.read_parquet(D / f"{name}.parquet").iloc[0]


def per(f, ef):
    return 1 / f, ef / f ** 2


def rng(r, k, fmt):
    return f"${r[k]:{fmt}}^{{+{r[k + '_upper'] - r[k]:{fmt}}}}_{{-{r[k] - r[k + '_lower']:{fmt}}}}$"


def main():
    g = row("GaiaSource")
    lpv = row("Variability__VariLongPeriodVariable")
    sp = row("SpuriousSignal")
    cl = pd.read_parquet(D / "Variability__VariClassifierResult.parquet").set_index("classifier_name").loc["Ovr"]
    em = row("Astrophysical_parameters__ApEmission")
    xp = row("Astrophysical_parameters__ApXp")
    rvs = row("Astrophysical_parameters__ApRvs")

    rows = []
    sec = lambda t: rows.append(rf"  \multicolumn{{2}}{{l}}{{\textit{{{t}}}}} \\")  # noqa: E731
    add = lambda q, v: rows.append(f"  \\quad {q} & {v} \\\\")  # noqa: E731

    sec(r"\texttt{gaia\_source}")
    add(r"$G$, $G_{\rm BP} - G_{\rm RP}$", f"{g.phot_g_mean_mag:.3f}, {g.bp_rp:.3f}")
    add(r"$\varpi$ [mas]", f"${g.parallax:.3f} \\pm {g.parallax_error:.3f}$")
    add(r"parallax bias $Z$ [mas]", f"${g.tentative_parallax_bias:.3f}$")
    add(r"$\mu_{\alpha^*}$, $\mu_\delta$ [mas\,yr$^{-1}$]",
        f"${g.pmra:.3f} \\pm {g.pmra_error:.3f}$, ${g.pmdec:.3f} \\pm {g.pmdec_error:.3f}$")
    add("RUWE; excess noise [mas]", f"{g.ruwe:.2f}; {g.astrometric_excess_noise:.2f}")
    add(r"$\nu_{\rm eff}$ used in astrometry [$\mu$m$^{-1}$]", f"{g.nu_eff_used_in_astrometry:.4f}")
    add(r"\texttt{non\_single\_star} (\texttt{all\_source\_flags})", f"{int(row('All-source__AllSourceFlags').non_single_star)}")
    add(r"RV [\kms] (\texttt{all\_source\_rvs})", f"${g.radial_velocity:.1f} \\pm {g.radial_velocity_error:.1f}$")
    add(r"\texttt{phot\_variable\_best\_class}", str(g.phot_variable_best_class))

    sec(r"\texttt{vari\_long\_period\_variable} (harmonic models)")
    f, ef = np.asarray(lpv.model_rv_frequency), np.asarray(lpv.model_rv_frequency_error)
    A, eA = np.asarray(lpv.model_rv_amplitude), np.asarray(lpv.model_rv_amplitude_error)
    P1, eP1 = per(f[0], ef[0])
    add(r"RV: mean [\kms]", f"${lpv.model_rv_mean:.2f} \\pm {lpv.model_rv_mean_error:.2f}$")
    add(r"RV: main term $P$ [d], amplitude [\kms]", f"${P1:.2f} \\pm {eP1:.2f}$, ${A[0]:.2f} \\pm {eA[0]:.2f}$")
    add(r"RV: $P/2$ harmonic amplitude [\kms]", f"${A[1]:.2f} \\pm {eA[1]:.2f}$")
    others = [k for k in range(2, len(f)) if A[k] > 3 * eA[k]]
    add(r"RV: other terms $P$ [d] (amplitude [\kms])",
        ", ".join(f"{1 / f[k]:.0f} ({A[k]:.2f})" for k in others))
    fg = np.asarray(lpv.model_phot_frequency)
    Ag, eAg = np.asarray(lpv.model_g_amplitude), np.asarray(lpv.model_g_amplitude_error)
    add(r"$G$: main term $P$ [d], amplitude [mag]", f"{1 / fg[0]:.2f}, ${Ag[0]:.3f} \\pm {eAg[0]:.3f}$")

    sec(r"\texttt{spurious\_signal} (diagnostics)")
    add(r"astrometry: circular-orbit period [d]",
        f"{1 / sp.astro_circ_freq:.1f} ($\\log_{{10}}$ FAP $= {sp.astro_circ_freq_fap:.1f}$; {int(sp.astro_n_obs)} obs.)")
    add(r"photometry: period [d]", f"{1 / sp.phot_g_freq:.1f} ($\\log_{{10}}$ FAP $= {sp.phot_g_freq_fap:.1f}$)")

    sec("Classification")
    add(r"variability classifier (one-vs-rest)",
        f"{cl.classifier_best_class_name}, $p = {cl.classifier_best_class_prob:.2f}$ (training star)")
    add(r"emission-line class (ESP-ELS)",
        f"T Tauri ($p = {em.classprob_espels_ttauristar:.2f}$), dMe ({em.classprob_espels_dmestar:.2f})")
    add(r"H$\alpha$ pseudo-EW (ESP-ELS) [nm]", f"${xp.ew_espels_halpha:.2f} \\pm {xp.ew_espels_halpha_uncertainty:.2f}$")

    sec(r"Single-star astrophysical parameters")
    add(r"GSP-Phot: $T_{\rm eff}$ [K], $\log g$, [M/H]",
        f"{xp.teff_gspphot:.0f}, {xp.logg_gspphot:.2f}, ${xp.mh_gspphot:+.2f}$")
    add(r"GSP-Phot: $A_0$ [mag], distance [pc]", f"${xp.azero_gspphot:.2f}$, {xp.distance_gspphot:.0f}")
    add(r"GSP-Spec (calibrated): $T_{\rm eff}$ [K], $\log g$, [M/H]",
        f"{rvs.teff_gspspec_calib:.0f}, {rvs.logg_gspspec_calib:.2f}, ${rvs.mh_gspspec_calib:+.2f}$")
    add(r"FLAME (XP): $R$ [\Rsun], $L$ [L$_\odot$], $M$ [\Msun]",
        f"{rng(xp, 'radius_flame', '.0f')}, {rng(xp, 'lum_flame', '.0f')}, {rng(xp, 'mass_flame', '.2f')}")
    add(r"FLAME (RVS): $R$ [\Rsun], $L$ [L$_\odot$], $M$ [\Msun]",
        f"{rng(rvs, 'radius_flame_spec', '.0f')}, {rng(rvs, 'lum_flame_spec', '.0f')}, {rng(rvs, 'mass_flame_spec', '.2f')}")

    lines = [r"\begin{table*}",
             r"  \caption{Selected Gaia DR4 catalogue values for T CrB (source\_id 1220110705972528512). All of them come",
             r"  from pipelines that treat T CrB as a single star (or, for the variability models, as a single variable",
             r"  source); none accounts for the orbit or the hot component. The DR4 catalogue contains no binary solution",
             r"  for T CrB. Uncertainties are as published; for the astrophysical parameters, the quoted ranges are the",
             r"  16th--84th percentiles.}",
             r"  \label{tab:catalogue}",
             r"  \begin{tabular}{ll}",
             r"  \hline",
             r"  Quantity & Value \\",
             r"  \hline",
             *rows,
             r"  \hline",
             r"  \end{tabular}",
             r"\end{table*}", ""]
    out = HERE / "overleaf/tab_catalogue.tex"
    out.write_text("\n".join(lines))
    print("wrote", out)
    print("\n".join(rows))


if __name__ == "__main__":
    main()
