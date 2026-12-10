"""Epoch data from the Gaia DR4 bulk-download server (https://cdn.gea.esac.esa.int/Gaia/gdr4/).

Used when DataLink is unavailable. Files are VOParquet, partitioned by sky region:
  <Product>/data/region=<R>/sector_<S>/<Product>_<R>_<S>_<N>.parquet
R = HEALPix base pixel (hex digit 0-B) + base-4 nested sub-pixel digits (adaptive depth). A source's
HEALPix level-12 nested index is source_id >> 35, so its region is the longest listed prefix of
that index written the same way. Within a region only the Parquet row groups whose source_id range
contains the source are read (HTTP range requests), never whole files.

Products: epoch astrometry (Golden sample: G < 16 only), epoch photometry (all sources).

    python -m dr4triples dayzero-cdn --release gaiadr4     # then: dayzero --release gaiadr4 --offline
"""
from __future__ import annotations

import logging
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import requests

log = logging.getLogger("dr4triples")
BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"
PRODUCTS = {
    "EPOCH_ASTROMETRY": "Golden_sample/EpochAstrometryGoldenSample",
    "EPOCH_PHOTOMETRY": "Photometry/EpochPhotometry",
}
# only what the day-zero analysis uses (row groups are ~130 MB compressed; this reads ~1/2 to 1/3 of it)
COLUMNS = {
    "Golden_sample/EpochAstrometryGoldenSample": [
        "source_id", "transit_id", "ra0", "dec0", "obs_time_tcb", "obs_time_bary_corr", "scan_pos_angle",
        "parallax_factor_al", "centroid_pos_al", "centroid_pos_error_al", "used_by_agis_al", "g_mag",
        "agis_source_excess_noise", "multipeak", "blended", "gates"],
    "GaiaSource": [
        "source_id", "ref_epoch", "ra", "ra_error", "dec", "dec_error", "parallax", "parallax_error",
        "parallax_over_error", "pmra", "pmra_error", "pmdec", "pmdec_error", "ruwe", "astrometric_excess_noise",
        "astrometric_excess_noise_sig", "astrometric_params_solved", "phot_g_mean_mag", "bp_rp",
        "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "non_single_star", "radial_velocity",
        "radial_velocity_error"],
    "Photometry/EpochPhotometry": [
        "source_id", "transit_id", "g_obs_time", "g_flux", "g_flux_error", "g_mag", "bp_obs_time", "bp_mag",
        "rp_obs_time", "rp_mag", "transit_proc_flags"],
}


def region_digits(source_id: int) -> str:
    hp12 = int(source_id) >> 35
    base, sub = hp12 >> 24, hp12 & ((1 << 24) - 1)
    digits = "".join(str((sub >> (2 * (11 - k))) & 3) for k in range(12))
    return "0123456789AB"[base] + digits


@lru_cache(maxsize=None)
def inventory(product: str) -> dict[str, list[str]]:
    """{region: [file paths]} from the product's _data_file_sizes.txt."""
    r = requests.get(BASE + product + "/_data_file_sizes.txt", timeout=120)
    r.raise_for_status()
    inv: dict[str, list[str]] = {}
    for line in r.text.splitlines():
        p = line.split()[0] if line.strip() else ""
        if "region=" not in p:
            continue
        reg = p.split("region=")[1].split("/")[0]
        inv.setdefault(reg, []).append(p.lstrip("./"))
    return inv


def files_for(product: str, source_id: int) -> list[str]:
    inv = inventory(product)
    d = region_digits(source_id)
    for n in range(len(d), 0, -1):
        if d[:n] in inv:
            return sorted(inv[d[:n]])
    return []


def _fs():
    import aiohttp
    import fsspec
    return fsspec.filesystem("https", block_size=32 * 2 ** 20,
                             client_kwargs={"timeout": aiohttp.ClientTimeout(total=1800, sock_read=300)})


def retry(fn, *a, tries: int = 4, **k):
    """Call fn, retrying on network errors with a growing pause (the CDN times out under load)."""
    import time
    for n in range(tries):
        try:
            return fn(*a, **k)
        except Exception as e:  # noqa: BLE001
            if n == tries - 1:
                raise
            log.warning("cdn: %s failed (%s: %s); retry %d", getattr(fn, "__name__", "read"), type(e).__name__,
                        str(e)[:120], n + 1)
            time.sleep(20 * (n + 1))


def read_source(product: str, source_id: int) -> pd.DataFrame:
    return retry(_read_source, product, source_id)


def _read_source(product: str, source_id: int) -> pd.DataFrame:
    """All rows of one source: scans the region's files, reading only matching row groups."""
    import fsspec
    import pyarrow.parquet as pq

    fs = _fs()
    out = []
    for path in files_for(product, source_id):
        url = BASE + product + "/" + path
        with fs.open(url, "rb") as fh:
            pf = pq.ParquetFile(fh)
            md = pf.metadata
            j = pf.schema_arrow.get_field_index("source_id")
            rgs, lo_all, hi_all = [], [], []
            for i in range(md.num_row_groups):
                st = md.row_group(i).column(j).statistics
                if st is None or not st.has_min_max:
                    rgs.append(i)
                    continue
                lo_all.append(st.min)
                hi_all.append(st.max)
                if st.min <= source_id <= st.max:
                    rgs.append(i)
            if not rgs:
                # files in a region are ordered by source_id: stop once past it
                if lo_all and min(lo_all) > source_id:
                    break
                continue
            cols = [c for c in COLUMNS.get(product, []) if c in pf.schema_arrow.names] or None
            t = pf.read_row_groups(rgs, columns=cols).to_pandas()
            t = t[t["source_id"] == source_id]
            if len(t):
                out.append(t)
                log.info("cdn: %s %s: %d rows from %s", product.split("/")[-1], source_id, len(t), path)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def fetch(d: Path, sids: list[int], g_mag: dict[int, float] | None = None, workers: int = 6) -> dict:
    """Write datalink/<sid>/CDN_<KIND>.parquet for each source (skips files already there)."""
    from concurrent.futures import ThreadPoolExecutor

    def one(job):
        sid, kind, product = job
        sd = d / "datalink" / str(sid)
        sd.mkdir(parents=True, exist_ok=True)
        f = sd / f"CDN_{kind}.parquet"
        if f.exists():
            return job, "cached"
        if kind == "EPOCH_ASTROMETRY" and g_mag and g_mag.get(sid, 99) > 16.5:
            return job, "G > 16: not in the golden sample (needs DataLink)"
        try:
            t = read_source(product, sid)
        except Exception as e:  # noqa: BLE001
            log.warning("cdn: %s %s failed: %s", kind, sid, e)
            return job, f"failed: {type(e).__name__}: {str(e)[:150]}"
        if not len(t):
            return job, "not found"
        t.to_parquet(f)
        return job, f"ok ({len(t)} rows)"

    jobs = [(sid, k, p) for sid in sids for k, p in PRODUCTS.items()]
    with ThreadPoolExecutor(max_workers=workers) as ex:
        res = dict(ex.map(one, jobs))
    status = {f"{sid} {kind}": v for (sid, kind, _), v in res.items()}
    import json
    (d / "datalink").mkdir(parents=True, exist_ok=True)
    (d / "datalink" / "_cdn_status.json").write_text(json.dumps(status, indent=1))
    return status


def sources_from_cone(d: Path, dz: dict, near_arcsec: float = 3.0) -> tuple[list[int], dict[int, float]]:
    """Targets and neighbours within near_arcsec from cone.csv (or, before it exists, the DR3 ids)."""
    f = d / "cone.csv"
    if f.exists():
        c = pd.read_csv(f)
        c = c[c["is_target"] | (c["sep_arcsec"] <= near_arcsec)]
        return [int(x) for x in c["source_id"]], dict(zip(c["source_id"].astype("int64"), c["phot_g_mean_mag"]))
    return [t["dr3_source_id"] for t in dz["targets"]], {}


# ----------------------------------------------------------------------------- positions -> HEALPix -> files
def _spread(v: np.ndarray) -> np.ndarray:
    """Interleave the bits of v with zeros (bit k -> bit 2k)."""
    v = v.astype(np.uint64)
    out = np.zeros_like(v)
    for k in range(30):
        out |= ((v >> np.uint64(k)) & np.uint64(1)) << np.uint64(2 * k)
    return out


def ang2pix_nest(level: int, ra_deg, dec_deg) -> np.ndarray:
    """HEALPix NESTED pixel index (as in healpy.ang2pix(nest=True, lonlat=True)), no healpy needed."""
    nside = 1 << level
    ra = np.radians(np.atleast_1d(np.asarray(ra_deg, float)))
    z = np.sin(np.radians(np.atleast_1d(np.asarray(dec_deg, float))))
    za = np.abs(z)
    tt = np.mod(ra, 2 * np.pi) * 2 / np.pi  # [0, 4)
    face = np.zeros(z.shape, np.int64)
    ix = np.zeros(z.shape, np.int64)
    iy = np.zeros(z.shape, np.int64)
    eq = za <= 2.0 / 3.0
    # equatorial region
    t1 = nside * (0.5 + tt[eq])
    t2 = nside * z[eq] * 0.75
    jp = (t1 - t2).astype(np.int64)
    jm = (t1 + t2).astype(np.int64)
    ifp, ifm = jp // nside, jm // nside
    face[eq] = np.where(ifp == ifm, ifp | 4, np.where(ifp < ifm, ifp, ifm + 8))
    ix[eq] = jm & (nside - 1)
    iy[eq] = nside - (jp & (nside - 1)) - 1
    # polar caps
    po = ~eq
    ntt = np.minimum(3, tt[po].astype(np.int64))
    tp = tt[po] - ntt
    tmp = nside * np.sqrt(3 * (1 - za[po]))
    jp = np.minimum((tp * tmp).astype(np.int64), nside - 1)
    jm = np.minimum(((1 - tp) * tmp).astype(np.int64), nside - 1)
    north = z[po] >= 0
    face[po] = np.where(north, ntt, ntt + 8)
    ix[po] = np.where(north, nside - jm - 1, jp)
    iy[po] = np.where(north, nside - jp - 1, jm)
    return (face.astype(np.uint64) * np.uint64(nside) ** 2 + _spread(ix) + (_spread(iy) << np.uint64(1))).astype(np.int64)


def disc_pixels(ra, dec, radius_deg, level) -> np.ndarray:
    """Level-`level` nested pixels touching a disc (dense sampling + one pixel-size margin)."""
    pix_deg = np.degrees(np.sqrt(4 * np.pi / (12 * 4 ** level)))
    r = radius_deg + 1.5 * pix_deg
    step = pix_deg / 3
    n = int(np.ceil(r / step))
    g = np.arange(-n, n + 1) * step
    xx, yy = np.meshgrid(g, g)
    keep = np.hypot(xx, yy) <= r
    from ..fap import offset_position
    sep = np.hypot(xx[keep], yy[keep])
    pa = np.degrees(np.arctan2(xx[keep], yy[keep]))
    pra, pdec = offset_position(ra, dec, sep, pa)
    return np.unique(ang2pix_nest(level, pra, pdec))


def sid_ranges(pixels: np.ndarray, level: int) -> list[tuple[int, int]]:
    """Merged [lo, hi) source_id ranges for level-`level` pixels (source_id >> 35 = level-12 pixel)."""
    sh = 35 + 2 * (12 - level)
    out = []
    for p in sorted(int(x) for x in pixels):
        lo, hi = p << sh, (p + 1) << sh
        if out and out[-1][1] == lo:
            out[-1] = (out[-1][0], hi)
        else:
            out.append((lo, hi))
    return out


def region_range(name: str) -> tuple[int, int]:
    """[lo, hi) source_id range of a region named <base hex digit><base-4 digits>."""
    base = "0123456789AB".index(name[0])
    lev = len(name) - 1
    pix = base * 4 ** lev + (int(name[1:], 4) if lev else 0)
    sh = 35 + 2 * (12 - lev)
    return pix << sh, (pix + 1) << sh


@lru_cache(maxsize=None)
def inventory_any(product: str) -> dict[str, list[str]]:
    """Like inventory(), but products without region partitioning come back as {"*": [all files]}."""
    r = requests.get(BASE + product + "/_data_file_sizes.txt", timeout=120)
    r.raise_for_status()
    inv: dict[str, list[str]] = {}
    for line in r.text.splitlines():
        p = line.split()[0] if line.strip() else ""
        if not p.endswith(".parquet"):
            continue
        reg = p.split("region=")[1].split("/")[0] if "region=" in p else "*"
        inv.setdefault(reg, []).append(p.lstrip("./"))
    return inv


def read_ranges(product: str, ranges: list[tuple[int, int]], columns: list[str] | None = None,
                workers: int = 8) -> pd.DataFrame:
    """Rows whose source_id lies in any [lo, hi) range: only overlapping region files and row groups are read."""
    import fsspec
    import pyarrow.parquet as pq
    from concurrent.futures import ThreadPoolExecutor

    inv = inventory_any(product)
    lo_all, hi_all = min(a for a, _ in ranges), max(b for _, b in ranges)

    def overlaps(a, b):
        return any(a < hi and b > lo for lo, hi in ranges)

    files = []
    for reg, fl in inv.items():
        if reg == "*":
            files += fl
        else:
            a, b = region_range(reg)
            if overlaps(a, b):
                files += fl
    cols = columns if columns is not None else COLUMNS.get(product)

    def one(path):
        return retry(_one, path)

    def _one(path):
        fs = _fs()
        with fs.open(BASE + product + "/" + path, "rb") as fh:
            pf = pq.ParquetFile(fh)
            md = pf.metadata
            j = pf.schema_arrow.get_field_index("source_id")
            rgs = []
            for i in range(md.num_row_groups):
                st = md.row_group(i).column(j).statistics
                if st is None or not st.has_min_max or overlaps(st.min, st.max + 1):
                    rgs.append(i)
            if not rgs:
                return None
            use = [c for c in (cols or []) if c in pf.schema_arrow.names] or None
            t = pf.read_row_groups(rgs, columns=use).to_pandas()
        sid = t["source_id"].values.astype("int64")
        keep = np.zeros(len(t), bool)
        for lo, hi in ranges:
            keep |= (sid >= lo) & (sid < hi)
        return t[keep] if keep.any() else None

    with ThreadPoolExecutor(max_workers=workers) as ex:
        parts = [x for x in ex.map(one, files) if x is not None and len(x)]
    log.info("cdn: %s: %d files checked, %d rows in range", product.split("/")[-1], len(files),
             sum(len(p) for p in parts))
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


def cone(ra: float, dec: float, radius_deg: float, columns: list[str] | None = None, level: int | None = None,
         prefilter=None) -> pd.DataFrame:
    """All GaiaSource rows within radius_deg of (ra, dec), with separation in arcsec (column sep_arcsec)."""
    from ..fap import sep_matrix_arcsec
    if level is None:  # pixel ~ radius/2, between level 6 and 12
        level = int(np.clip(np.floor(np.log2(np.degrees(np.sqrt(4 * np.pi / 12)) / max(radius_deg, 1e-4))), 6, 12))
    rngs = sid_ranges(disc_pixels(ra, dec, radius_deg, level), level)
    t = read_ranges("GaiaSource", rngs, columns)
    if not len(t):
        return t
    if prefilter is not None:
        t = t[prefilter(t)]
    t = t.assign(sep_arcsec=sep_matrix_arcsec(ra, dec, t["ra"].values, t["dec"].values)[0])
    return t[t["sep_arcsec"] <= radius_deg * 3600].reset_index(drop=True)
