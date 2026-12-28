"""Does the AGIS CCD selection (used_by_agis_al) bias the T CrB orbit?

AGIS rejects CCD observations (and whole transits) as outliers against a single-star model, which could
preferentially remove data where the orbital displacement is large. We rebuild the per-transit abscissae with
three CCD selections and refit the baseline joint model (since 28 Dec 2026: xpfix_badrift5_fdxp_q, i.e. fixed XP
chromatic shift, 5th-order field-of-view drift, free lambda, gate-10 transit excluded) to each:

  agis      CCDs with used_by_agis_al (the baseline; 202 transits)
  af_valid  all AF CCDs (not the sky mapper) with a finite centroid and error, in the same 202 transits
  all       as af_valid, but in every transit that has any such CCD (adds AGIS-rejected transits)
  all_clean as all, but only transits with >= 5 valid CCDs and median centroid error < 0.3 mas (a data-quality
            cut that removes two AGIS-rejected transits with 2 CCDs / 7 mas errors and 0.5 mas errors)

"all" is fitted to its best fit only (no MCMC): those two transits lie 919 and 7 mas off and wreck it.

    PYTHONPATH=. python tcrb_paper/scripts/ccd_selection_test.py [--nsteps 4000]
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
RA, DEC = 239.875652, 25.920229
FD_XP = str(HERE / "results/xp_hotfrac_bb_E0.10.csv")
NU_XP = str(HERE / "results/nu_eff_xp_bb_E0.10.csv")
BASE = dict(fix_P=227.5494, fd_xp=FD_XP, fov_floors=True, free_lambda=True, chrom_xp=NU_XP, xp_zero=0.03, ba_drift=5)


def selection(ea, mode):
    ea = ea.copy()
    agis = ea.used_by_agis_al.apply(lambda u: np.asarray(u, bool))
    valid = [np.isfinite(np.asarray(c, float)) & np.isfinite(np.asarray(e, float)) & (np.arange(len(c)) > 0)
             for c, e in zip(ea.centroid_pos_al, ea.centroid_pos_error_al)]   # slot 0 is the sky mapper
    if mode == "agis":
        sel = list(agis)
    elif mode == "af_valid":
        sel = [v if a.any() else a for v, a in zip(valid, agis)]
    elif mode == "all":
        sel = valid
    else:   # all_clean: as "all", but only transits with >= 5 valid CCDs and median centroid error < 0.3 mas
        err = [np.asarray(e, float) for e in ea.centroid_pos_error_al]
        sel = [v if (v.sum() >= 5 and np.median(e[v]) < 0.3) else np.zeros_like(v) for v, e in zip(valid, err)]
    ea["used_by_agis_al"] = [np.asarray(s, bool) for s in sel]
    ea = ea[[s.any() for s in sel]]
    return ea


def run(tr, nsteps, rng_seed=42):
    cf = tr.cf.values
    J.colour_factor = lambda t, weighted=False: cf          # colour factors from the same CCD selection
    rvd = J.load(None)[1]
    m = J.Model(tr, rvd, 1, **BASE)
    bf = J.best_fit(m)
    out = {"n_transits": int(len(tr)), "best_fit": {k: float(v) for k, v in m.unpack(bf.x).items()}}
    if nsteps:
        nw, nd = 48, len(bf.x)
        p0 = bf.x + 1e-3 * np.random.default_rng(rng_seed).standard_normal((nw, nd))
        s = emcee.EnsembleSampler(nw, nd, m.logp)
        s.run_mcmc(p0, nsteps, progress=False)
        chain = s.get_chain(discard=nsteps // 3, thin=10, flat=True)
        dv = J.derived(m, chain)
        out["posterior"] = {k: J.pc(v) for k, v in dv.items() if k in ("alpha_mas", "lam", "i_deg", "Omega_deg", "plx_mas",
                                                                       "K_kms", "s_ast_mas", "s_ast1_mas")}
    return m, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nsteps", type=int, default=4000)
    a = ap.parse_args()
    ea = pd.read_parquet(HERE / "data/EpochAstrometryGoldenSample.parquet")
    res, trs = {}, {}
    for mode in ("agis", "af_valid", "all", "all_clean"):
        tr = CT.transits(selection(ea, mode), RA, DEC)
        tr = tr[~tr.transit_id.isin(list(J.EXCLUDE_TRANSITS))].reset_index(drop=True)
        trs[mode] = tr
        m, out = run(tr, 0 if mode == "all" else a.nsteps)
        res[mode] = out
        p = out.get("posterior", {})
        print(mode, out["n_transits"], {k: [round(x, 3) for x in v] for k, v in p.items()})
    # residuals of the added transits against the baseline model
    m, _ = run(trs["agis"], 0)
    base = res["agis"]["best_fit"]
    added = trs["all"][~trs["all"].transit_id.isin(trs["agis"].transit_id)]
    J.colour_factor = lambda t, weighted=False: added.cf.values
    rvd = J.load(None)[1]
    ma = J.Model(added, rvd, 1, **BASE)
    coef = m.lin5(base)[0]
    resid = ma.w - ma.orbit_w(base) - ma.X5 @ coef
    sig = np.sqrt(ma.sig ** 2 + ma.floor2(base))
    res["added_transits"] = [dict(transit_id=int(t), year=round(2000 + (jd - 2451544.5) / 365.25, 3), n_ccd=int(n),
                                  resid_mas=round(float(r), 3), sig_mas=round(float(s), 3), z=round(float(r / s), 2))
                             for t, jd, n, r, s in zip(added.transit_id, added.jd, added.n_ccd, resid, sig)]
    for row in res["added_transits"]:
        print(row)
    (HERE / "results/ccd_selection_test.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
