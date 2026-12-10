"""Is the chromatic astrometric error caused by changes of the CCD gate (readout configuration)?

T CrB (G ~ 8.8) is observed with gated CCD readout, and the gate differs between transits. Using the per-transit
residuals of the fixed-P joint fit *without* chromatic terms (results/transit_residuals_fixP.csv, from
noise_diag.py), compare the colour-factor correlation within each gate group, and the chi2 gain of a gate-offset
term with that of the chromatic (colour-factor) term.

    python tcrb_paper/scripts/gate_test.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parents[1]


def chi2(X, y, w):
    c = np.linalg.lstsq(X * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]
    return float(np.sum(w * (y - X @ c) ** 2)), c.tolist()


def main():
    m = pd.read_csv(HERE / "results/transit_residuals_fixP.csv").dropna(subset=["res", "cf_al", "gate_med"])
    res, cf, gate, w = m.res.values, m.cf_al.values, m.gate_med.values, 1 / m.sig.values ** 2
    lo = gate <= 4
    one = np.ones(len(m))
    out = {"n_transits": len(m), "gate_counts": {str(k): int(v) for k, v in m.gate_med.value_counts().sort_index().items()},
           "gate4_by_year": m[lo].year.astype(int).value_counts().sort_index().to_dict(),
           "rho_res_cf_all": float(spearmanr(res, cf)[0]),
           "rho_res_cf_gate_ge7": float(spearmanr(res[~lo], cf[~lo])[0]),
           "rho_res_cf_gate_le4": float(spearmanr(res[lo], cf[lo])[0]),
           "cf_median_gate_ge7": float(np.median(cf[~lo])), "cf_median_gate_le4": float(np.median(cf[lo]))}
    for lab, X in (("none", one[:, None]), ("cf", np.column_stack([one, cf])), ("gate4", np.column_stack([one, lo])),
                   ("cf+gate4", np.column_stack([one, cf, lo]))):
        out[f"chi2_{lab}"], out[f"coef_{lab}"] = chi2(X, res, w)
    out = {k: (round(v, 4) if isinstance(v, float) else v) for k, v in out.items()}
    (HERE / "results/gate_test.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
