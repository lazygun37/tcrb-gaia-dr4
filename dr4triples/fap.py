"""Single-shot false-alarm probability for wide companions (KTB22 method).

Reproduces the chance-coincidence test of Knigge, Toonen & Boekholt (2022,
Appendix A), as used for T Pyx:

* Search radius R = angular size of `au_limit` (1e5 AU) at the target parallax.
* Candidates: Gaia sources within R with parallax_over_error >= 5.
* Viable match:  plx_sig = |plx_t - plx_c| / hypot(err_t, err_c) < nsig  and
                 excess  = (dmu - dmu_max) / sig_dmu < nsig,
  dmu_max = C * sqrt(plx_t^3 / sep_arcsec), sig_dmu = quadrature sum of all
  four PM errors, C = 2 pi sqrt(M_tot/Msun) / sqrt(1000).
* GoF = sqrt(max(excess, 0)^2 + plx_sig^2); the best match has the lowest GoF.
* 1002 mock copies of the target (same astrometry) are placed at the centres of
  the densest packing of 1003 equal circles (cci1003, central circle removed),
  scaled by pack_scale * R so the mock regions do not overlap.
* p_single  = fraction of mocks with exactly one viable match
  p_any     = fraction with >= 1;  p_ge_n = fraction with >= n_real viable
  as-good counts: mocks whose best viable match is at least as good as the
  real best match (in plx, in PM excess, in both, or in GoF).

Pipeline specifics (the only deviations from the stand-alone script):
* One cone query per target fetches every candidate within (pack_scale+1)R.
  The parallax part of the viability cut is applied server-side exactly; the
  PM part is applied server-side at its loosest (separation =
  prefilter_min_sep_arcsec from a mock centre), so only sources that could be
  viable within that distance of a mock centre are skipped.
* C is taken from each target's total mass (config companions.total_mass_*),
  unless fap.coefficient is set (e.g. 0.44 to match the T Pyx code).
"""
from __future__ import annotations

import logging
import math

import numpy as np
import pandas as pd

from .config import out_dir, root, write_fits

log = logging.getLogger("dr4triples")

COLS = ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmra_error",
        "pmdec", "pmdec_error", "phot_g_mean_mag", "bp_rp", "ruwe"]


# ---------------------------------------------------------------------------
# geometry
# ---------------------------------------------------------------------------
def load_packing(cfg) -> np.ndarray:
    f = root(cfg) / cfg["fap"]["pack_file"]
    off = np.loadtxt(f)[:, 1:]
    off = off[np.hypot(off[:, 0], off[:, 1]) > 1e-9]  # drop central circle (the target)
    assert off.shape == (1002, 2), off.shape
    return off


def offset_position(ra0, dec0, sep_deg, pa_deg):
    """Exact spherical offset by sep at position angle pa (E of N)."""
    ra0, dec0, s, pa = map(np.radians, (ra0, dec0, sep_deg, pa_deg))
    dec = np.arcsin(np.sin(dec0) * np.cos(s) + np.cos(dec0) * np.sin(s) * np.cos(pa))
    ra = ra0 + np.arctan2(np.sin(pa) * np.sin(s) * np.cos(dec0),
                          np.cos(s) - np.sin(dec0) * np.sin(dec))
    return np.degrees(ra) % 360.0, np.degrees(dec)


def _unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]


def sep_matrix_arcsec(ra1, dec1, ra2, dec2):
    """Pairwise separations [arcsec], shape (len1, len2)."""
    a, b = _unit(np.atleast_1d(ra1), np.atleast_1d(dec1)), _unit(np.atleast_1d(ra2), np.atleast_1d(dec2))
    dots = np.clip(a @ b.T, -1, 1)
    return np.degrees(np.arccos(dots)) * 3600.0


def coefficient(cfg, mass: float) -> float:
    c = cfg["fap"].get("coefficient")
    return float(c) if c is not None else 2 * math.pi * math.sqrt(mass) / math.sqrt(1000.0)


# ---------------------------------------------------------------------------
# the test
# ---------------------------------------------------------------------------
def metrics(t: dict, s: pd.DataFrame, sep: np.ndarray, C: float, nsig: float) -> dict:
    plx_sig = np.abs(t["parallax"] - s["parallax"].values) / np.hypot(t["parallax_error"], s["parallax_error"].values)
    dmu = np.hypot(t["pmra"] - s["pmra"].values, t["pmdec"] - s["pmdec"].values)
    with np.errstate(divide="ignore"):
        dmu_max = C * np.sqrt(1.0 / sep) * np.sqrt(t["parallax"] ** 3)
    sig_dmu = np.sqrt(t["pmra_error"] ** 2 + t["pmdec_error"] ** 2
                      + s["pmra_error"].values ** 2 + s["pmdec_error"].values ** 2)
    excess = (dmu - dmu_max) / sig_dmu
    gof = np.sqrt(np.maximum(excess, 0) ** 2 + plx_sig ** 2)
    viable = (plx_sig < nsig) & (excess < nsig)
    return dict(plx_sig=plx_sig, dmu=dmu, dmu_max=dmu_max, sig_dmu=sig_dmu,
                excess=excess, gof=gof, viable=viable)


def single_shot(cfg, t: dict, field: pd.DataFrame, C: float, off: np.ndarray):
    """Run the KTB22 test for one target.

    Returns (real_rows DataFrame of all candidates in the real region with
    metrics, summary dict, per-mock DataFrame).
    """
    fc = cfg["fap"]
    nsig = float(fc["nsig"])
    R = float(fc["au_limit"]) * t["parallax"] / 1000.0  # arcsec
    env = float(fc["pack_scale"]) * R
    field = field[field["source_id"] != t["source_id"]]
    field = field[field["parallax"] / field["parallax_error"] >= float(fc["candidate_min_parallax_over_error"])]

    # mock centres
    sep_mock = np.hypot(off[:, 0], off[:, 1]) * env / 3600.0
    pa_mock = np.degrees(np.arctan2(off[:, 0], off[:, 1]))
    mra, mdec = offset_position(t["ra"], t["dec"], sep_mock, pa_mock)

    # real region
    s_real = sep_matrix_arcsec(t["ra"], t["dec"], field["ra"].values, field["dec"].values)[0]
    inr = s_real <= R
    sub = field[inr].copy()
    m = metrics(t, sub, s_real[inr], C, nsig)
    for k, v in m.items():
        sub[k] = v
    sub["sep"] = s_real[inr]
    sub["R_arcsec"] = R
    v = m["viable"]
    n_real = int(v.sum())
    if n_real:
        ib = int(np.argmin(np.where(v, m["gof"], np.inf)))
        real = dict(plx_sig=float(m["plx_sig"][ib]), excess_clip=float(max(m["excess"][ib], 0)),
                    gof=float(m["gof"][ib]))
    else:
        real = None

    # mocks
    nm = len(mra)
    n_viable = np.zeros(nm, int)
    best = {k: np.full(nm, np.nan) for k in ("gof", "plx_sig", "excess", "sep", "G")}
    if len(field):
        # The mock regions do not overlap (spacing > 2R), so a source lies within R
        # of at most one mock centre: its nearest one. A KD-tree on the 1002 mock
        # centres gives exactly the same (mock, source) pairs as the full
        # separation matrix, in O(N) memory (fields can hold ~2e6 sources).
        from scipy.spatial import cKDTree

        tree = cKDTree(_unit(mra, mdec))
        chord, jall = tree.query(_unit(field["ra"].values, field["dec"].values), k=1)
        sep_all = np.degrees(2 * np.arcsin(np.clip(chord / 2, 0, 1))) * 3600.0
        ii = np.nonzero(sep_all <= R)[0]
        jj = jall[ii]
        sep_in = sep_all[ii]
        if len(jj):
            mm = metrics(t, field.iloc[ii], sep_in, C, nsig)
            vv = mm["viable"]
            np.add.at(n_viable, jj[vv], 1)
            g = np.where(vv, mm["gof"], np.inf)
            order = np.lexsort((g, jj))  # by mock, then GoF
            jj_o, g_o = jj[order], g[order]
            first = np.r_[True, jj_o[1:] != jj_o[:-1]]
            for k_idx in np.nonzero(first & np.isfinite(g_o))[0]:
                j, src = jj_o[k_idx], order[k_idx]
                best["gof"][j] = mm["gof"][src]
                best["plx_sig"][j] = mm["plx_sig"][src]
                best["excess"][j] = mm["excess"][src]
                best["sep"][j] = sep_in[src]
                best["G"][j] = field["phot_g_mean_mag"].values[ii[src]]

    one, anyv = n_viable == 1, n_viable >= 1
    summ = {"R_arcsec": R, "envelope_arcmin": env / 60.0, "C": C, "n_field": int(len(field)),
            "n_candidates_real": int(inr.sum()), "n_viable_real": n_real,
            "n_mock_any": int(anyv.sum()), "n_mock_exactly1": int(one.sum()),
            "p_single": float(one.sum() / nm), "p_any": float(anyv.sum() / nm),
            "p_ge_n": float((n_viable >= max(n_real, 1)).sum() / nm)}
    if real:
        exc = np.maximum(best["excess"], 0)
        for lab, mask in (("1", one), ("any", anyv)):
            summ[f"asgood_plx_{lab}"] = int((mask & (best["plx_sig"] <= real["plx_sig"])).sum())
            summ[f"asgood_pm_{lab}"] = int((mask & (exc <= real["excess_clip"])).sum())
            summ[f"asgood_both_{lab}"] = int((mask & (best["plx_sig"] <= real["plx_sig"])
                                               & (exc <= real["excess_clip"])).sum())
            summ[f"asgood_gof_{lab}"] = int((mask & (best["gof"] <= real["gof"])).sum())
        summ["best_gof_real"] = real["gof"]
        # headline numbers (as quoted for T Pyx)
        summ["fap_single_shot"] = summ["p_single"] if n_real == 1 else summ["p_ge_n"]
        summ["fap_as_good"] = summ["asgood_gof_any"] / nm
    per_mock = pd.DataFrame({"mock_id": np.arange(nm), "ra": mra, "dec": mdec, "n_viable": n_viable,
                             **{f"best_{k}": v_ for k, v_ in best.items()}})
    return sub, summ, per_mock


# ---------------------------------------------------------------------------
# pipeline step
# ---------------------------------------------------------------------------
def hex_tiles(ra0: float, dec0: float, radius_deg: float, tile_deg: float):
    """Centres of circles of radius tile_deg covering a cap of radius_deg.

    Hexagonal grid in an azimuthal-equidistant frame around (ra0, dec0); the
    spacing is shrunk by 8% to absorb the projection's tangential stretch
    (< 3% out to 22 deg) so neighbouring tiles always overlap.
    """
    r = tile_deg / 1.08
    dx, dy = r * math.sqrt(3), 1.5 * r
    ny = int(math.ceil((radius_deg + tile_deg) / dy)) + 1
    nx = int(math.ceil((radius_deg + tile_deg) / dx)) + 1
    xs, ys = [], []
    for iy in range(-ny, ny + 1):
        for ix in range(-nx, nx + 1):
            x = ix * dx + (dx / 2 if iy % 2 else 0.0)
            y = iy * dy
            if math.hypot(x, y) <= radius_deg + tile_deg:
                xs.append(x)
                ys.append(y)
    xs, ys = np.array(xs), np.array(ys)
    return offset_position(ra0, dec0, np.hypot(xs, ys), np.degrees(np.arctan2(xs, ys)))


def build_queries(cfg, gaia, t: pd.DataFrame, masses: np.ndarray,
                  cache_dir=None) -> list[tuple[str, str]]:
    """One query per target, or several tiles for very large envelopes.

    A target is tiled (keys '<target_id>#<k>') if its envelope cone is larger
    than fap.tile_above_deg, or if its single query failed in an earlier run,
    unless a cached single-query result already exists.
    """
    import hashlib

    fc = cfg["fap"]
    nsig = float(fc["nsig"])
    cpoe = float(fc["candidate_min_parallax_over_error"])
    smin = float(fc.get("prefilter_min_sep_arcsec", 0.1))
    tile_above = float(fc.get("tile_above_deg", 5.0))
    tile_r = float(fc.get("tile_radius_deg", 2.0))
    cols = gaia.cols(COLS)
    items = []

    def L(x, fmt=".8f"):
        return f"({x:{fmt}})"  # parenthesised: 'a - -1' would start an SQL comment

    def cached(q, suffix):
        if cache_dir is None:
            return False
        h = hashlib.sha1((q + gaia.release).encode()).hexdigest()[:14]
        return (cache_dir / f"fap_{h}{suffix}").exists()

    for (_, r), M in zip(t.iterrows(), masses):
        C = coefficient(cfg, M)
        R = float(fc["au_limit"]) * r["parallax"] / 1000.0
        rq = (float(fc["pack_scale"]) + 1.0) * R * 1.02 / 3600.0
        lim = C * math.sqrt(r["parallax"] ** 3 / smin)
        pm_e2 = r["pmra_error"] ** 2 + r["pmdec_error"] ** 2
        pmlim = f"({L(lim, '.6f')} + {nsig}*SQRT(g.pmra_error*g.pmra_error + g.pmdec_error*g.pmdec_error + {L(pm_e2)}))"
        pmra, pmdec = L(r["pmra"], ".6f"), L(r["pmdec"], ".6f")
        cuts = f"""  AND g.parallax > {cpoe} * g.parallax_error
  AND ABS(g.parallax - {L(r['parallax'], '.6f')}) < {nsig} * SQRT(g.parallax_error*g.parallax_error + {L(r['parallax_error'] ** 2)})
  AND (g.pmra - {pmra})*(g.pmra - {pmra}) + (g.pmdec - {pmdec})*(g.pmdec - {pmdec}) < {pmlim} * {pmlim}"""

        def cone(ra, dec, rad):
            return f"""SELECT {cols}
FROM {gaia.release}.gaia_source AS g
WHERE 1 = CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', {L(ra)}, {L(dec)}, {L(rad)}))
{cuts}"""

        q = cone(r["ra"], r["dec"], rq)
        tile = (rq > tile_above or cached(q, ".failed")) and not cached(q, ".fits")
        if not tile:
            items.append((r["target_id"], q))
            continue
        tra, tdec = hex_tiles(r["ra"], r["dec"], rq, tile_r)
        for k, (a_, d_) in enumerate(zip(tra, tdec)):
            items.append((f"{r['target_id']}#{k}", cone(a_, d_, tile_r)))
    return items


def run_fap(cfg, gaia) -> pd.DataFrame:
    from .companions import _mass

    d = out_dir(cfg, gaia.release)
    a = pd.read_csv(d / "astrometry.csv", dtype={"source_id": "Int64"})
    t = a[a["feasible"]].copy().reset_index(drop=True)
    masses = _mass(cfg, t)
    off = load_packing(cfg)
    log.info("fap: KTB22 single-shot test around %d feasible targets in %s", len(t), gaia.release)
    from .tap import read_cached

    # load=False: keep only file paths; each field is read, processed and freed in turn
    res = gaia.many(build_queries(cfg, gaia, t, masses, d / "cache" / "fap"),
                    d / "cache" / "fap", "fap", load=False)
    # group tiled targets: '<tid>#<k>' -> list of paths (None if any tile failed)
    grouped: dict = {}
    for key, path in res.items():
        tid = key.split("#")[0]
        if "#" not in key:
            grouped[tid] = None if path is None else [path]
        elif tid not in grouped or grouped[tid] is not None:
            grouped[tid] = None if path is None else grouped.get(tid, []) + [path]
    res = grouped

    all_rows, summ_rows = [], []
    for (_, r), M in zip(t.iterrows(), masses):
        if r["target_id"] in res and res[r["target_id"]] is None:
            summ_rows.append({"target_id": r["target_id"], "M_tot": M, "status": "query_failed"})
            continue
        paths = res.get(r["target_id"]) or []
        parts = []
        for path in paths:
            f = read_cached(path)
            if len(f):
                parts.append(f.to_pandas())
            del f
        field = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=COLS)
        del parts
        if len(paths) > 1:  # tiles overlap and reach beyond the envelope: trim to it
            field = field.drop_duplicates("source_id", ignore_index=True)
            rq = (float(cfg["fap"]["pack_scale"]) + 1.0) * float(cfg["fap"]["au_limit"]) \
                * r["parallax"] / 1000.0 * 1.02
            if len(field):
                sep = sep_matrix_arcsec(r["ra"], r["dec"], field["ra"].values, field["dec"].values)[0]
                field = field[sep <= rq].reset_index(drop=True)
        field.columns = [c.lower() for c in field.columns]
        tt = {k: float(r[k]) for k in ("ra", "dec", "parallax", "parallax_error", "pmra",
                                       "pmra_error", "pmdec", "pmdec_error")}
        tt["source_id"] = int(r["source_id"])
        sub, summ, _ = single_shot(cfg, tt, field, coefficient(cfg, M), off)
        summ.update({"target_id": r["target_id"], "M_tot": M, "status": "ok"})
        summ_rows.append(summ)
        if len(sub):
            sub = sub.rename(columns={c: f"c_{c}" for c in COLS})
            sub.insert(0, "target_id", r["target_id"])
            all_rows.append(sub)
    summ = pd.DataFrame(summ_rows)
    pairs = pd.concat(all_rows, ignore_index=True) if all_rows else pd.DataFrame()

    info = t[["target_id", "name", "cls", "subtype", "source_id", "parallax", "parallax_error",
              "pmra", "pmdec", "phot_g_mean_mag", "bp_rp", "ruwe"]].rename(
        columns=lambda x: x if x in ("target_id", "name", "cls", "subtype") else f"t_{x}")
    lead = ["target_id", "name", "cls", "subtype", "t_parallax", "t_parallax_error", "M_tot", "R_arcsec",
            "n_viable_real", "fap_single_shot", "fap_as_good", "p_single", "p_any", "p_ge_n",
            "n_mock_exactly1", "n_mock_any", "asgood_gof_1", "asgood_gof_any", "asgood_both_1",
            "best_gof_real", "n_field", "n_candidates_real", "C"]
    summ = info.merge(summ, on="target_id", how="right")
    summ = summ[[c for c in lead if c in summ] + [c for c in summ.columns if c not in lead]]
    summ.to_csv(d / "fap_summary.csv", index=False)

    if len(pairs):
        pairs["s_au"] = pairs["sep"] * 1000.0 / pairs["target_id"].map(t.set_index("target_id")["parallax"])
        # columns used by compare.py
        pairs["shift"] = 0
        pairs["candidate"] = pairs["viable"]
        pairs["pass_sep"] = True
        pairs["pass_plx"] = pairs["plx_sig"] < float(cfg["fap"]["nsig"])
        pairs["pass_pm"] = pairs["excess"] < float(cfg["fap"]["nsig"])
        pairs["dplx_nsig"] = pairs["plx_sig"]
        pairs["dmu_orb"] = pairs["dmu_max"]
        write_fits(pairs, d / "pairs_all.fits")
        cand = pairs[pairs["viable"]].merge(summ, on="target_id", how="left")
        cand["is_best"] = cand.groupby("target_id")["gof"].transform("min") == cand["gof"]
        lead = ["target_id", "name", "cls", "subtype", "is_best", "sep", "s_au", "fap_single_shot",
                "fap_as_good", "n_viable_real", "plx_sig", "excess", "gof", "dmu", "dmu_max", "sig_dmu",
                "t_source_id", "c_source_id", "t_phot_g_mean_mag", "c_phot_g_mean_mag", "c_bp_rp", "c_ruwe",
                "t_parallax", "c_parallax", "c_parallax_error"]
        cand = cand[[c for c in lead if c in cand] + [c for c in cand.columns if c not in lead]]
        cand = cand.sort_values(["fap_as_good", "fap_single_shot", "gof"])
        cand.to_csv(d / "candidates.csv", index=False)
    else:
        cand = pd.DataFrame()
        cand.to_csv(d / "candidates.csv", index=False)

    # look-elsewhere: expected number of chance single-viable-match targets in the sample
    nf = int((summ["status"] == "query_failed").sum())
    if nf:
        log.warning("fap: %d targets skipped because their query failed repeatedly: %s", nf,
                    ", ".join(summ.loc[summ["status"] == "query_failed", "name"].astype(str)))
    summ = summ[summ["status"] == "ok"] if nf else summ
    with_c = summ[summ["n_viable_real"] > 0]
    log.info("fap: %d of %d targets have >= 1 viable real match; expected from chance (sum p_any) = %.1f",
             len(with_c), len(summ), summ["p_any"].sum())
    for thr in (0.01, 0.001):
        sel = with_c[with_c["fap_single_shot"] < thr]
        sel2 = with_c[with_c["fap_as_good"] < thr]
        log.info("fap: targets with fap_single_shot < %g: %d; with fap_as_good < %g: %d "
                 "(expected false alarms ~ %.1f)", thr, len(sel), thr, len(sel2), thr * len(summ))
    log.info("fap: by class (targets with viable match / fap_as_good<0.001): %s",
             {c: (int((g["n_viable_real"] > 0).sum()), int((g["fap_as_good"] < 0.001).sum()))
              for c, g in summ.groupby("cls")})
    return summ
