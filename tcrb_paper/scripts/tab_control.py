"""LaTeX table for the EG And control analysis (appendix): our pipeline vs the DR4 Orbital solution vs the literature.

Reads results/control_egand.json (control_egand.py) and data/control_egand/nss.parquet; writes
overleaf/tab_control.tex. Literature values: Fekel et al. (2000), Kenyon & Garcia (2016); the predicted conjunction
epochs are their ephemerides propagated to the Gaia epoch.

    python tcrb_paper/scripts/tab_control.py
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parents[1]
P_F00, T_F00, eP_F00, eT_F00 = 482.57, 2450803.8 - 482.57 / 4, 0.53, 2.3    # Fekel+00: T0 = max velocity
P_KG, T_KG, eP_KG, eT_KG = 482.5, 2450208.108, 1.3, 0.672                   # KG16 "all": T0 = giant in front


def pm(v, dec):
    med, up, dn = v
    if abs(up - dn) <= 0.15 * max(up, dn):
        return f"${med:.{dec}f} \\pm {0.5 * (up + dn):.{dec}f}$"
    return f"${med:.{dec}f}^{{+{up:.{dec}f}}}_{{-{dn:.{dec}f}}}$"


def ephem(t, P0, T0, eP, eT):
    n = round((t - T0) / P0)
    return T0 + n * P0, (eT ** 2 + (n * eP) ** 2) ** 0.5


def main():
    r = json.loads((HERE / "results/control_egand.json").read_text())
    a, f = r["ba5_Pfix"], r["ba5_Pfree"]       # adopted model (FoV offsets + BA5 drift; BA4 before 15 Dec 2026)
    n = pd.read_parquet(HERE / "data/control_egand/nss.parquet").iloc[0]
    t = a["T_conj_front_BJD"][0]
    tf, etf = ephem(t, P_F00, T_F00, eP_F00, eT_F00)
    tk, etk = ephem(t, P_KG, T_KG, eP_KG, eT_KG)
    off = 2450000
    rows = [
        (r"$\porb$ [d]", f"482.57 (fixed); {pm(f['P_d'], 1)} (free)", f"${n.period:.1f} \\pm {n.period_error:.1f}$",
         r"$482.57 \pm 0.53$$^a$; $482.5 \pm 1.3$$^b$"),
        (r"$K$ [\kms]", pm(a["K_kms"], 2), "--", r"$7.32 \pm 0.27$$^a$; $7.30 \pm 0.13$$^b$"),
        (r"\quad near-IR spectra only", "", "--", r"$7.7 \pm 0.3$$^a$; $7.66 \pm 0.22$$^b$"),
        (r"$\gamma$ [\kms]", pm(a["gamma_gaia"], 2), "--", r"$-95.00 \pm 0.16$$^a$; $-94.74 \pm 0.09$$^b$"),
        (r"$T_{\rm conj}$ [BJD$-2450000$]$^c$", pm([a["T_conj_front_BJD"][0] - off] + a["T_conj_front_BJD"][1:], 1), "--",
         f"${tf - off:.1f} \\pm {etf:.1f}$$^a$; ${tk - off:.1f} \\pm {etk:.1f}$$^b$"),
        (r"$\alpha$ [mas]", pm(a["alpha_mas"], 3), f"${n.semi_major_axis:.3f} \\pm {n.semi_major_axis_error:.3f}$", "--"),
        (r"$i$ [deg]", pm(a["i_deg"], 1), f"${n.inclination:.1f} \\pm {n.inclination_error:.1f}$",
         r"$\gtrsim 70$ (UV eclipses)$^d$"),
        (r"$\Omega$ [deg]", pm(a["Omega_deg"], 1),
         f"${n.pos_ascending_node:.1f} \\pm {n.pos_ascending_node_error:.1f}$$^e$", "--"),
        (r"$\varpi$ (uncorrected) [mas]", pm(a["plx_mas"], 3), f"${n.parallax:.3f} \\pm {n.parallax_error:.3f}$", "--"),
        (r"$e$", "0 (fixed)", f"${n.eccentricity:.2f} \\pm {n.eccentricity_error:.2f}$", r"0 (adopted)$^{a,b}$"),
    ]
    lines = [r"\begin{table*}",
             r"  \caption{Control analysis of EG And: our pipeline (baseline model with field-of-view terms,",
             r"  $P$ fixed unless stated) compared with the independent DR4 astrometry-only orbit and with published",
             r"  ground-based orbits. Our $\Omega$ is the ascending node (RV-resolved).",
             r"  $^a$ \citet{Fekel2000}. $^b$ \citet{KenyonGarcia2016}, all published RVs. $^c$ Conjunction with the giant in",
             r"  front; for the literature, their ephemerides propagated to the \Gaia\ epoch. $^d$ See \citet{Shagatova2016}",
             r"  and references therein. $^e$ An astrometry-only orbit determines $\Omega$ only modulo $180^\circ$.}",
             r"  \label{tab:control}",
             r"  \begin{tabular}{llll}",
             r"  \hline",
             r"  Quantity & This pipeline & DR4 orbit (astrometry only) & Literature \\",
             r"  \hline"]
    lines += [f"  {q} & {x} & {y} & {z} \\\\" for q, x, y, z in rows]
    lines += [r"  \hline", r"  \end{tabular}", r"\end{table*}", ""]
    (HERE / "overleaf/tab_control.tex").write_text("\n".join(lines))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
