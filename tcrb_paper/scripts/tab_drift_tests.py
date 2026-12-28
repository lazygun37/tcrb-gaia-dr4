"""LaTeX tables for the appendix tests of the post-freeze systematic model (drift_tests.py):
overleaf/tab_controls.tex (control stars) and overleaf/tab_injection.tex (injection and recovery).

    PYTHONPATH=. python tcrb_paper/scripts/tab_drift_tests.py
"""
import json
from pathlib import Path

import numpy as np
import sys as _sys
_sys.path.insert(0, str(__import__('pathlib').Path(__file__).parent))
import drift_tests as DT  # noqa: E402
import pandas as pd

HERE = Path(__file__).resolve().parents[1]


def pmf(v, e, dec=0):
    return f"${v:+.{dec}f} \\pm {e:.{dec}f}$"


def controls(js):
    c = pd.DataFrame(js["controls"]).sort_values("bp_rp")
    v = js["validate"]
    rows = []
    for _, r in c.iterrows():
        d, e = r.drift_coef_uas, r.drift_err_uas
        rows.append(f"  {r.source_id} & {r.G:.2f} & {r.bp_rp:.2f} & {r.n} & {r.alpha_none:.3f} & {r.alpha_drift:.3f} & "
                    f"{r.floor_none:.3f} & {r.floor_drift:.3f} & {r.dchi2_drift:.1f} & "
                    f"{r.fov_diff_rms_uas:.0f} & {pmf(1e3 * r.dnu_within, 1e3 * r.dnu_within_err, 1)} \\\\")
    a, b = v["fits"]["xp"], v["fits"]["xp+drift"]
    dchi = v["comparisons"]["xp+drift vs xp"]["dchi2"]
    dn = v["within_transit_dnu"]
    t = (f"  T CrB$^a$ & 8.78 & 2.31 & 201 & {a['alpha']:.3f} & {b['alpha']:.3f} & {a['floor']:.3f} & {b['floor']:.3f} & "
         f"{dchi:.0f} & {v['drift_rms_uas']:.0f} & "
         f"{pmf(1e3 * dn[0], 1e3 * dn[1], 1)} \\\\")
    lines = [r"\begin{table*}",
             r"  \caption{Single-star control fits. Five stars of similar brightness within $0.4^\circ$ of T CrB, which",
             r"  share its scanning law, fitted with the fast linear version of our model (fixed period; orbit, five",
             r"  astrometric parameters and a noise floor), without and with the field-of-view terms (an along-scan offset for",
             r"  each field of view and a 5th-order drift of their difference, $\Delta(\tau)$). $\alpha$ is the (spurious)",
             r"  photocentre semi-major axis and $s$ the fitted noise floor; $\Delta\chi^2$ is the improvement from the seven terms at",
             r"  fixed noise floor, and rms is the rms of the fitted field-of-view",
             r"  terms about their means over the transits. $\Delta\nu_{\rm eff}$ is the chromatic error measured within the transits, from",
             r"  the slope of the CCD centroids against \texttt{colour\_factor\_al} (independent of all fitted terms).",
             r"  $^a$ With its XP chromatic shift removed.}",
             r"  \label{tab:controls}",
             r"  \begin{tabular}{lcccccccccc}",
             r"  \hline",
             r"  Source & $G$ & $G_{\rm BP}-G_{\rm RP}$ & $N_{\rm tr}$ & \multicolumn{2}{c}{$\alpha$ [mas]} & \multicolumn{2}{c}{$s$ [mas]} & $\Delta\chi^2$ & rms & $\Delta\nu_{\rm eff}$ \\",
             r"  & & & & none & FoV & none & FoV & & [$\mu$as] & [$10^{-3}\,\mu$m$^{-1}$] \\",
             r"  \hline", *rows, r"  \hline", t, r"  \hline", r"  \end{tabular}", r"\end{table*}", ""]
    (HERE / "overleaf/tab_controls.tex").write_text("\n".join(lines))
    return "\n".join(lines)


def injection():
    d = pd.read_csv(HERE / "results/drift_injection.csv", dtype={"drift": str})
    hw = lambda x: 0.5 * (np.percentile(x, 84) - np.percentile(x, 16))  # noqa: E731
    rows = []
    for mode, lab in (("TCrB", "T CrB"), ("random", "random")):
        for j, k in enumerate((0.0, 1.0, 2.0)):
            cells = []
            for dr in ("-1", DT.DRIFT):
                for it in (60.0, 65.0, 70.0):
                    g = d[(d["mode"] == mode) & (d.k == k) & (d.i_true == it) & (d.drift == dr)].di
                    cells.append(f"${np.median(g):+.1f}$ ({hw(g):.1f})")
            da = [np.median(d[(d["mode"] == mode) & (d.k == k) & (d.drift == dr)].dalpha) for dr in ("-1", DT.DRIFT)]
            rows.append(f"  {lab if j == 0 else ''} & {int(k)} & " + " & ".join(cells) + f" & ${da[0]:+.3f}$ & ${da[1]:+.3f}$ \\\\")
        rows.append(r"  \hline")
    js = json.loads((HERE / "results/drift_tests.json").read_text())["inject"]
    o = js["orbit"]
    lines = [r"\begin{table*}",
             r"  \caption{Injection--recovery tests of the field-of-view terms. T CrB's orbit ($\alpha = "
             + f"{o['alpha']:.3f}" + r"$~mas)",
             r"  was injected at inclination $i_{\rm true}$ into the real abscissae of the five control stars, together with",
             r"  T CrB's fitted field-of-view terms multiplied by $k$, and Gaussian noise up to T CrB's noise floor. The",
             r"  node was either T CrB's ($\Omega = " + f"{o['Omega']:.0f}" + r"^\circ$, $\omega = " + f"{o['omega']:.0f}" + r"^\circ$) or random. Each cell gives the median",
             r"  of $i_{\rm fit} - i_{\rm true}$ (degrees) over 500 realizations (100 per control star), with half the 16th--84th",
             r"  percentile range in parentheses, for fits without and with the field-of-view terms. The last two columns give the",
             r"  median bias in $\alpha$ (mas).}",
             r"  \label{tab:injection}",
             r"  \begin{tabular}{llccccccrr}",
             r"  \hline",
             r"  Node & $k$ & \multicolumn{3}{c}{no field-of-view terms} & \multicolumn{3}{c}{with field-of-view terms} & \multicolumn{2}{c}{$\Delta\alpha$ [mas]} \\",
             r"  & & $i_{\rm true} = 60^\circ$ & $65^\circ$ & $70^\circ$ & $60^\circ$ & $65^\circ$ & $70^\circ$ & none & FoV \\",
             r"  \hline", *rows, r"  \end{tabular}", r"\end{table*}", ""]
    (HERE / "overleaf/tab_injection.tex").write_text("\n".join(lines))
    return "\n".join(lines)


def main():
    js = json.loads((HERE / "results/drift_tests.json").read_text())
    print(controls(js))
    print(injection())


if __name__ == "__main__":
    main()
