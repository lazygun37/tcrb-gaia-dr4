"""Empirical test of the Omega/omega sign convention of joint_fit.py against Gaia DR4 AstroSpectroSB1 solutions.

For near-circular DR4 combined astrometric+spectroscopic solutions near T CrB, fit the DR4 epoch astrometry and
epoch RVS radial velocities with joint_fit.Model (circular, P fixed to the catalogue value, no systematics terms)
and compare (i, Omega, argument of latitude u = omega + nu at T_REF) with the catalogue's Campbell elements. If our
convention matched Gaia's only up to the usual ambiguity, Omega and u would differ by 180 deg.

    PYTHONPATH=. python tcrb_paper/scripts/omega_convention_test.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import chrom_tests as CT  # noqa: E402
from joint_fit import T_REF, Model, best_fit  # noqa: E402

from dr4triples.dayzero import cdn  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
REF_EPOCH_JD = 2457936.875      # J2017.5 (TCB), the DR4 reference epoch from which t_periastron is counted


def main():
    cand = pd.read_parquet(HERE / "data/omega_test_candidates.parquet")
    ids = [int(s) for s in cand.source_id]
    out = HERE / "data/omega_test"
    out.mkdir(exist_ok=True)
    ea_f, rv_f = out / "epoch_astrometry.parquet", out / "rvs_epoch.parquet"
    if not ea_f.exists():
        cdn.read_ranges("Golden_sample/EpochAstrometryGoldenSample", [(s, s + 1) for s in ids], columns=[]).to_parquet(ea_f)
        cdn.read_ranges("Spectroscopy/RvsEpochParametersSingle", [(s, s + 1) for s in ids], columns=[]).to_parquet(rv_f)
    ea, rv = pd.read_parquet(ea_f), pd.read_parquet(rv_f)
    rows = []
    for _, c in cand.iterrows():
        sid = int(c.source_id)
        e, r = ea[ea.source_id == sid], rv[(rv.source_id == sid) & rv.rv_validity_flag]
        if len(e) < 20 or len(r) < 10:
            print(sid, "skipped: epochs", len(e), len(r))
            continue
        tr = CT.transits(e, float(c.ra), float(c.dec))
        rvd = pd.DataFrame({"jd": 2455197.5 + r.obs_time_rv.values, "v": r.radial_velocity.values.astype(float),
                            "e": r.radial_velocity_error.values.astype(float), "set": 0})
        m = Model(tr, rvd, 1, fix_P=float(c.period))
        bf = best_fit(m)
        d = m.unpack(bf.x)
        i_fit = np.degrees(np.arccos(d["cosi"]))
        t_peri = REF_EPOCH_JD + float(c.t_periastron)
        u_cat = (float(c.arg_periastron) + 360.0 * (T_REF - t_peri) / float(c.period)) % 360
        dOm = (d["Omega"] - float(c.pos_ascending_node) + 180) % 360 - 180
        du = (d["omega"] - u_cat + 180) % 360 - 180
        rows.append(dict(source_id=sid, P=c.period, e=c.eccentricity, n_ast=len(tr), n_rv=len(rvd),
                         alpha_cat=c.semi_major_axis, alpha_fit=d["alpha"], i_cat=c.inclination, i_fit=i_fit,
                         Omega_cat=c.pos_ascending_node, Omega_fit=d["Omega"], dOmega=dOm,
                         u_cat=u_cat, u_fit=d["omega"], du=du, K_cat=c.semi_amplitude_primary, K_fit=d["K"]))
    t = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print(t.round(2).to_string(index=False))
    t.to_csv(HERE / "results/omega_convention_test.csv", index=False)


if __name__ == "__main__":
    main()
