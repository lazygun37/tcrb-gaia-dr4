"""LaTeX tables for the appendix on the chromatic correction (control stars and injection-recovery).

Reads results/chrom_tests.json and results/chrom_injection.csv (chrom_tests.py) and writes
overleaf/tab_controls.tex and overleaf/tab_injection.tex, which main.tex \\input's.

    python tcrb_paper/scripts/tab_chrom_tests.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "overleaf"
# T CrB itself with the same fast linear model (chrom_tests.py; RESULTS.md section 2a)
TCRB = dict(name="T CrB", G=8.78, bp_rp=2.31, n=202, a0=0.437, a2=0.487, s0=0.147, s2=0.090, dchi2=277,
            c=(0.0043, 0.0195, 0.0138))


def controls():
    js = json.loads((HERE / "results/chrom_tests.json").read_text())["controls"]
    rows = {}
    for c in js:
        r = rows.setdefault(c["source_id"], dict(name=str(c["source_id"]), G=c["G"], bp_rp=c["bp_rp"], n=c["n"]))
        k = "0" if c["chrom_order"] < 0 else "2"
        r["a" + k], r["s" + k] = c["alpha"], c["floor"]
        if k == "2":
            r["dchi2"], r["c"], r["ce"] = c["dchi2_chrom"], c["chrom"], c["chrom_err"]
    rows = sorted(rows.values(), key=lambda r: r["bp_rp"])
    lines = [r"\begin{table*}",
             r"  \caption{Single-star control fits. Five stars of similar brightness within $0.4^\circ$ of T CrB, which",
             r"  share its scanning law, fitted with the fast linear version of our model (fixed period; orbit, five",
             r"  astrometric parameters and a noise floor), without and with the quadratic chromatic term. $\alpha$ is",
             r"  the (spurious) photocentre semi-major axis, $s$ the fitted noise floor, and $c_0, c_1, c_2$ the",
             r"  coefficients of $\Delta\nu_{\rm eff}(t) = c_0 + c_1\tau + c_2\tau^2$ ($\mu$m$^{-1}$, with $\tau$ in yr from",
             r"  J2017.5). $\Delta\chi^2$ is the improvement from the three chromatic terms at fixed noise floor. T CrB is",
             r"  shown for comparison.}",
             r"  \label{tab:controls}",
             r"  \begin{tabular}{lcccccccccc}",
             r"  \hline",
             r"  Source & $G$ & $G_{\rm BP}-G_{\rm RP}$ & $N_{\rm tr}$ & \multicolumn{2}{c}{$\alpha$ [mas]} &"
             r" \multicolumn{2}{c}{$s$ [mas]} & $\Delta\chi^2$ & $c_1$ & $c_2$ \\",
             r"  & & & & none & chrom. & none & chrom. & & [$10^{-3}$] & [$10^{-3}$] \\",
             r"  \hline"]
    for r in rows:
        c1 = f"${1e3 * r['c'][1]:+.1f} \\pm {1e3 * r['ce'][1]:.1f}$"
        c2 = f"${1e3 * r['c'][2]:+.1f} \\pm {1e3 * r['ce'][2]:.1f}$"
        lines.append(f"  {r['name']} & {r['G']:.2f} & {r['bp_rp']:.2f} & {r['n']} & {r['a0']:.3f} & {r['a2']:.3f} & "
                     f"{r['s0']:.3f} & {r['s2']:.3f} & {r['dchi2']:.1f} & {c1} & {c2} \\\\")
    t = TCRB
    lines += [r"  \hline",
              f"  {t['name']} & {t['G']:.2f} & {t['bp_rp']:.2f} & {t['n']} & {t['a0']:.3f} & {t['a2']:.3f} & "
              f"{t['s0']:.3f} & {t['s2']:.3f} & {t['dchi2']} & ${1e3 * t['c'][1]:+.1f}$ & ${1e3 * t['c'][2]:+.1f}$ \\\\",
              r"  \hline", r"  \end{tabular}", r"\end{table*}", ""]
    (OUT / "tab_controls.tex").write_text("\n".join(lines))


def injection():
    x = pd.read_csv(HERE / "results/chrom_injection.csv")

    def cell(v):
        q = np.percentile(v, [16, 50, 84])
        return f"${q[1]:+.1f}$ ({0.5 * (q[2] - q[0]):.1f})"

    lines = [r"\begin{table*}",
             r"  \caption{Injection--recovery tests of the chromatic correction. T CrB's orbit ($\alpha = 0.485$~mas) was",
             r"  injected at inclination $i_{\rm true}$ into the real abscissae of the five control stars, together with",
             r"  T CrB's fitted $\Delta\nu_{\rm eff}(t)$ multiplied by $k$ (and by each star's own colour factors), and Gaussian",
             r"  noise up to T CrB's noise floor. The node was either T CrB's ($\Omega = 356^\circ$, $\omega = 223^\circ$) or",
             r"  random. Each cell gives the median of $i_{\rm fit} - i_{\rm true}$ (degrees) over 500 realizations (100 per",
             r"  control star), with half the 16th--84th percentile range in parentheses, for fits without and with the",
             r"  quadratic chromatic term. The last two columns give the median bias in $\alpha$.}",
             r"  \label{tab:injection}",
             r"  \begin{tabular}{llccccccrr}",
             r"  \hline",
             r"  Node & $k$ & \multicolumn{3}{c}{no chromatic term} & \multicolumn{3}{c}{quadratic chromatic term} &"
             r" \multicolumn{2}{c}{$\Delta\alpha$ [mas]} \\",
             r"  & & $i_{\rm true} = 55^\circ$ & $62^\circ$ & $69^\circ$ & $55^\circ$ & $62^\circ$ & $69^\circ$ & none & chrom. \\",
             r"  \hline"]
    for mode, lab in (("TCrB", "T CrB"), ("random", "random")):
        for k in (0.0, 1.0, 2.0):
            s = x[(x.Omega_mode == mode) & (x.chrom_scale == k)]
            cells = [cell(s[(s.chrom_order == o) & (s.i_true == it)].di) for o in (-1, 2) for it in (55.0, 62.0, 69.0)]
            da = [f"${s[s.chrom_order == o].dalpha.median():+.3f}$" for o in (-1, 2)]
            lines.append(f"  {lab if k == 0 else ''} & {k:.0f} & " + " & ".join(cells + da) + r" \\")
        if mode == "TCrB":
            lines.append(r"  \hline")
    lines += [r"  \hline", r"  \end{tabular}", r"\end{table*}", ""]
    (OUT / "tab_injection.tex").write_text("\n".join(lines))


if __name__ == "__main__":
    controls()
    injection()
    print("wrote", OUT / "tab_controls.tex", OUT / "tab_injection.tex")
