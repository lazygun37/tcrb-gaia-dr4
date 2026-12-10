"""Read epoch products (DataLink files or TAP tables) and normalise them.

The DR4 epoch-astrometry data model is not public yet, so columns are found by name patterns
(first match wins) and every choice is logged to epoch/<slug>_columns.json. Wrong picks can be
overridden with `epoch_columns` in dayzero.yaml.

Normalised astrometry, one row per FoV transit (CCD rows are averaged, weighted):
    jd       BJD(TCB)
    w        along-scan abscissa [mas]   (an arbitrary offset a*sin(psi) + b*cos(psi) is harmless)
    sig      its uncertainty [mas]
    psi      scan position angle [rad]   (w = dra* sin psi + ddec cos psi)
    pf       along-scan parallax factor
    n_ccd, transit_id (if available), fov (if available)
Normalised photometry: jd, band, mag, flux, flux_error, transit_id.
"""
from __future__ import annotations

import json
import logging
import re
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table

log = logging.getLogger("dr4triples")
GAIA_T0 = 2455197.5  # Gaia epoch times are BJD(TCB) - 2455197.5 (J2010.0)

# ordered regexes on lower-case column names
PATTERNS = {
    "time": [r"^obs_time_tcb$", r"^time_tcb$", r"transit_time", r"^obs_time", r"^time$", r"^epoch$",
             r"time", r"^t$", r"jd"],
    "w": [r"^abscissa$", r"^w$", r"centroid_pos_al$", r"^pos_al$", r"^al_pos(ition)?$",
          r"(^|_)al(_|$).*(pos|abscissa|residual|coord)", r"(pos|abscissa|residual|coord).*(^|_)al$",
          r"along_scan.*(pos|abscissa|residual)", r"abscissa"],
    "w_err": [r"^abscissa_err(or)?$", r"^w_err(or)?$", r"centroid_pos_error_al$", r"^pos_al_err(or)?$",
              r"(^|_)al(_|$).*(err|error|sigma|unc)", r"(err|error|sigma|unc).*(^|_)al$",
              r"abscissa.*(err|unc)"],
    "psi": [r"^psi$", r"^scan_pos_angle$", r"^scan_angle$", r"scan.*(angle|direction)", r"position_angle_scan",
            r"^theta$"],
    "pf": [r"^pf$", r"parallax_factor_al", r"^parallax_factor$", r"parallax_?factor(?!.*(ac|across))",
           r"plx.*fac(?!.*(ac|across))"],
    "transit_id": [r"^transit_id$", r"transit_?id"],
    "ccd": [r"^ccd$", r"^ccd_id$", r"ccd_?(id|number|row|strip)?$", r"^strip"],
    "fov": [r"^fov$", r"fov"],
    "reject": [r"^rejected$", r"reject", r"outlier", r"^excluded", r"^is_bad"],
    "keep": [r"^used_by_agis_al$", r"used_by_agis(?!.*ac)"],
}
AVOID = {"w": r"(err|error|sigma|unc|ac$|_ac_|across|corr|flag)", "psi": r"(err|error)",
         "pf": r"(err|error|_ac$|across)", "time": r"(err|error|_ac$)"}


def read_any(path: Path) -> list[Table]:
    """All tables in a product file (VOTable/FITS/ECSV/CSV)."""
    s = path.suffix.lower()
    try:
        if s in (".xml", ".vot", ".votable") or path.read_bytes()[:4000].upper().find(b"VOTABLE") >= 0:
            from astropy.io.votable import parse
            return [t.to_table() for t in parse(str(path), verify="ignore").iter_tables()]
        if s in (".fits", ".fit", ".fz", ".gz"):
            from astropy.io import fits
            out = []
            with fits.open(path) as h:
                for k, hdu in enumerate(h):
                    if isinstance(hdu, (fits.BinTableHDU, fits.TableHDU)):
                        out.append(Table.read(path, hdu=k))
            return out
        if s == ".ecsv":
            return [Table.read(path, format="ascii.ecsv")]
        if s == ".csv":
            return [Table.read(path, format="ascii.csv")]
        if s == ".parquet":
            return [Table.read(path, format="parquet")]
        if s == ".pkl":  # written by fetch.all_tables (our own cache)
            import pickle
            with open(path, "rb") as fh:
                return [pickle.load(fh)]
    except Exception as e:  # noqa: BLE001
        log.warning("dayzero: cannot read %s (%s)", path.name, e)
    return []


def classify(path: Path, t: Table) -> str:
    """epoch_astrometry | epoch_photometry | rvs | xp | other."""
    n = path.name.lower() + " " + " ".join(c.lower() for c in t.colnames)
    meta = " ".join(str(v).lower() for v in t.meta.values())[:2000]
    if re.search(r"epoch_?astrom|epochastrom|astrometr", n + meta) or _find(t.colnames, "w") and _find(t.colnames, "psi"):
        return "epoch_astrometry"
    if re.search(r"epoch_?phot|epochphot", n + meta) or {"band", "mag"} <= {c.lower() for c in t.colnames} \
            or any(c.lower().startswith("g_transit") for c in t.colnames):
        return "epoch_photometry"
    if "rvs" in n:
        return "rvs"
    if "xp" in n or "bp_rp" in n:
        return "xp"
    return "other"


def _find(cols, key, override=None):
    if override:
        o = override.get(key)
        if o:
            for c in cols:
                if c.lower() == o.lower():
                    return c
            log.warning("dayzero: epoch_columns.%s = %r not among the columns", key, o)
    low = {c.lower(): c for c in cols}
    for p in PATTERNS[key]:
        for lc, c in low.items():
            if re.search(p, lc) and not (key in AVOID and re.search(AVOID[key], lc)):
                return c
    return None


def products(d: Path, sids: list[int], tables: dict[str, pd.DataFrame] | None = None) -> dict:
    """{kind: [(source_id, origin, Table)]} from datalink/<sid>/ files and TAP tables."""
    out: dict = {}
    for sid in sids:
        sd = d / "datalink" / str(sid)
        if not sd.is_dir():
            continue
        for p in sorted(sd.iterdir()):
            if p.name.startswith(".") or p.is_dir():
                continue
            for t in read_any(p):
                if "source_id" in [c.lower() for c in t.colnames]:
                    sc = next(c for c in t.colnames if c.lower() == "source_id")
                    t = t[np.asarray(t[sc]).astype("int64") == sid] if len(set(np.asarray(t[sc]))) > 1 else t
                out.setdefault(classify(p, t), []).append((sid, p.name, t))
    td = d / "tables"
    if td.is_dir():
        for p in sorted(td.glob("*")):
            if not re.search(r"epoch|transit", p.stem) or p.suffix not in (".csv", ".xml", ".pkl"):
                continue
            if p.suffix == ".csv" and (p.with_suffix(".xml").exists() or p.with_suffix(".pkl").exists()):
                continue
            for t in read_any(p):
                sc = next((c for c in t.colnames if c.lower() == "source_id"), None)
                if sc is None:
                    continue
                for sid in sids:
                    sub = t[np.asarray(t[sc]).astype("int64") == sid]
                    if len(sub):
                        out.setdefault(classify(p, sub), []).append((sid, f"tap:{p.stem}", sub))
    return out


def _col(c) -> np.ndarray:
    """A scalar column as an array: 64-bit ids stay integers (a float round trip corrupts them)."""
    k = c.dtype.kind
    if k in "iu":
        return np.ma.filled(np.ma.asarray(c), -1).astype("int64")
    if k in "fb":
        return np.ma.filled(np.ma.asarray(c).astype(float), np.nan)
    return np.asarray(c)


def _explode(t: Table, cols: list[str]) -> pd.DataFrame:
    """Flatten a table whose rows may hold per-CCD arrays (DR4 epoch astrometry: one row per transit).

    Each row expands to as many rows as its array cells have elements (the first array column sets
    the count); scalar cells are repeated. Rows with empty arrays are dropped."""
    def is_arr(v):
        return isinstance(v, (list, tuple, np.ndarray)) and not isinstance(v, (str, bytes))

    arr_cols = [c for c in cols if len(t) and (t[c].ndim > 1 or (t[c].dtype == object and is_arr(t[c][0])))]
    if not arr_cols:
        return pd.DataFrame({c: _col(t[c]) for c in cols})
    lens = np.array([len(np.atleast_1d(x)) if x is not None else 0 for x in t[arr_cols[0]]])
    data = {}
    for c in cols:
        if c in arr_cols:
            parts = []
            for x, n in zip(t[c], lens):
                a = np.atleast_1d(np.asarray(x)) if x is not None else np.array([])
                a = np.ma.filled(a.astype(float), np.nan) if a.dtype.kind in "fiub" else a
                parts.append(a[:n] if len(a) >= n else np.r_[a, np.full(n - len(a), np.nan)])
            data[c] = np.concatenate(parts) if parts else np.array([])
        else:
            data[c] = np.repeat(_col(t[c]), lens)
    return pd.DataFrame(data)


def to_jd(x: np.ndarray, fmt: str = "auto") -> tuple[np.ndarray, str]:
    x = np.asarray(x, float)
    med = np.nanmedian(x)
    if fmt == "auto":
        fmt = ("jd" if 2.4e6 < med < 2.5e6 else "mjd" if 4e4 < med < 1e5 else "year" if 1990 < med < 2100
               else "gaia" if 500 < med < 5000 else "gaia_ns" if 1e16 < med < 1e18 else "unknown")
    if fmt == "jd":
        return x, fmt
    if fmt == "mjd":
        return x + 2400000.5, fmt
    if fmt == "year":
        return 2451545.0 + (x - 2000.0) * 365.25, fmt
    if fmt == "gaia":
        return x + GAIA_T0, fmt
    if fmt == "gaia_ns":  # DR4 obs_time_tcb: nanoseconds since J2010.0 (TCB)
        return GAIA_T0 + x / 86400e9, fmt
    raise ValueError(f"cannot interpret epoch times (median {med}); set time_format in dayzero.yaml")


def parallax_factor_al(jd, psi, ra_deg, dec_deg):
    """Along-scan parallax factor from the barycentric Earth position x 1.01 (Gaia at L2)."""
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time

    p = get_body_barycentric("earth", Time(jd, format="jd", scale="tcb")).xyz.to("au").value * 1.01
    X, Y, Z = p
    a, dlt = np.radians(ra_deg), np.radians(dec_deg)
    fa = X * np.sin(a) - Y * np.cos(a)
    fd = X * np.cos(a) * np.sin(dlt) + Y * np.sin(a) * np.sin(dlt) - Z * np.cos(dlt)
    return fa * np.sin(psi) + fd * np.cos(psi)


def _unit_scale(t: Table, col: str, forced: str) -> float:
    to_mas = {"mas": 1.0, "arcsec": 1e3, "deg": 3.6e6, "rad": 206264806.2}
    if forced and forced != "auto":
        return to_mas[forced]
    u = str(t[col].unit or "").lower().strip()
    for k, v in (("mas", 1.0), ("milliarcsec", 1.0), ("arcsec", 1e3), ("deg", 3.6e6), ("rad", 206264806.2),
                 ("uas", 1e-3), ("µas", 1e-3), ("microarcsec", 1e-3)):
        if k in u:
            return v
    return 1.0


def normalise_astrometry(t: Table, dz: dict, ra: float, dec: float, log_path: Path | None = None) -> pd.DataFrame:
    ov = dz.get("epoch_columns") or {}
    m = {k: _find(t.colnames, k, ov) for k in PATTERNS}
    info = {"columns": list(t.colnames), "mapping": m}
    need = [k for k in ("time", "w", "psi") if m[k] is None]
    if need:
        info["error"] = f"no column found for {need}"
        if log_path:
            log_path.write_text(json.dumps(info, indent=1, default=str))
        raise ValueError(f"epoch astrometry: no column for {need}; columns are {t.colnames}")
    cols = [c for c in m.values() if c]
    df = _explode(t, list(dict.fromkeys(cols)))
    jd, fmt = to_jd(df[m["time"]].values, dz.get("time_format", "auto"))
    psi = df[m["psi"]].values.astype(float)
    if np.nanmax(np.abs(psi)) > 2 * np.pi + 0.1:
        psi = np.radians(psi)
        info["psi_unit"] = "deg->rad"
    sw = _unit_scale(t, m["w"], (dz.get("epoch_units") or {}).get("w", "auto"))
    w = df[m["w"]].values.astype(float) * sw
    if m["w_err"]:
        sig = df[m["w_err"]].values.astype(float) * sw
    else:
        sig = np.full(len(w), np.nan)
        info["warning"] = "no abscissa error column: unit weights, errors from the fit scatter"
    if m["pf"]:
        pf = df[m["pf"]].values.astype(float)
    else:
        pf = parallax_factor_al(jd, psi, ra, dec)
        info["pf"] = "computed from the Earth ephemeris x 1.01"
    out = pd.DataFrame({"jd": jd, "w": w, "sig": sig, "psi": psi, "pf": pf})
    for k in ("transit_id", "ccd", "fov"):
        if m[k]:
            out[k] = df[m[k]].values
    if m["keep"]:
        kp = df[m["keep"]].values
        good = np.array([str(x).lower() in ("true", "1", "1.0", "yes") for x in kp])
        info["n_not_used_by_agis"] = int((~good).sum())
        out = out[good]
    if m["reject"]:
        rej = df[m["reject"]].values
        bad = np.array([str(x).lower() in ("true", "1", "1.0", "yes") for x in rej])
        out = out[~bad]
        info["n_rejected_flag"] = int(bad.sum())
    out = out[np.isfinite(out["jd"]) & np.isfinite(out["w"]) & np.isfinite(out["psi"])]
    info.update(time_format=fmt, w_scale_to_mas=sw, n_rows=len(out),
                w_median=float(np.nanmedian(out["w"])) if len(out) else None)
    if not len(out):
        info["error"] = "no rows with finite time, abscissa and scan angle"
        if log_path:
            log_path.write_text(json.dumps(info, indent=1, default=str))
        raise ValueError(info["error"])
    tr = per_transit(out)
    info["n_transits"] = len(tr)
    if log_path:
        log_path.write_text(json.dumps(info, indent=1, default=str))
    return tr


def per_transit(df: pd.DataFrame) -> pd.DataFrame:
    """Weighted mean over the CCDs of each FoV transit."""
    if "transit_id" in df:
        key = df["transit_id"].astype(str).values
    else:  # CCD crossings of one transit lie within ~1 min; FoV transits are >= 1.7 h apart
        o = np.argsort(df["jd"].values)
        df = df.iloc[o]
        key = np.cumsum(np.r_[1, np.diff(df["jd"].values) > 0.01 / 24 * 10])
    df = df.assign(_k=key)
    rows = []
    for k, g in df.groupby("_k", sort=False):
        s = g["sig"].values
        wt = 1 / s ** 2 if np.all(np.isfinite(s)) and np.all(s > 0) else np.ones(len(g))
        W = wt.sum()
        r = {"jd": np.sum(wt * g["jd"]) / W, "w": np.sum(wt * g["w"]) / W,
             "sig": np.sqrt(1 / W) if np.all(np.isfinite(s)) else np.nan,
             "psi": np.arctan2(np.sum(wt * np.sin(g["psi"])), np.sum(wt * np.cos(g["psi"]))),
             "pf": np.sum(wt * g["pf"]) / W, "n_ccd": len(g)}
        if len(g) >= 3:
            r["sig_scatter"] = np.sqrt(np.sum(wt * (g["w"] - r["w"]) ** 2) / W / (len(g) - 1))
        if "transit_id" in g:
            r["transit_id"] = g["transit_id"].iloc[0]
        if "fov" in g:
            r["fov"] = g["fov"].iloc[0]
        rows.append(r)
    return pd.DataFrame(rows).sort_values("jd").reset_index(drop=True)


def normalise_photometry(t: Table, dz: dict) -> pd.DataFrame:
    """DR3-style epoch photometry (rows per transit and band, or per-band arrays) -> long format."""
    low = {c.lower(): c for c in t.colnames}
    if "g_obs_time" in low:  # DR4: one row per transit, columns per band (g_obs_time, g_mag, bp_mag, ...)
        parts = []
        for b in ("g", "bp", "rp"):
            if f"{b}_obs_time" not in low or f"{b}_mag" not in low:
                continue
            sub = pd.DataFrame({"time": np.ma.filled(np.asarray(t[low[f"{b}_obs_time"]], float), np.nan),
                                "mag": np.ma.filled(np.asarray(t[low[f"{b}_mag"]], float), np.nan),
                                "band": b.upper()})
            if "transit_id" in low:
                sub["transit_id"] = np.asarray(t[low["transit_id"]])
            parts.append(sub)
        df = pd.concat(parts, ignore_index=True)
        df["jd"], _ = to_jd(df["time"].values, "gaia")
        return df[np.isfinite(df["jd"]) & np.isfinite(df["mag"])].reset_index(drop=True)
    if "band" in low and ("mag" in low or "flux" in low):
        cols = [low[c] for c in ("time", "band", "mag", "flux", "flux_error", "transit_id",
                                 "rejected_by_photometry", "rejected_by_variability") if c in low]
        df = _explode(t, cols)
        df.columns = [c.lower() for c in df.columns]
    else:  # DR3 COMBINED: g_transit_time, g_transit_mag, g_transit_flux, ...
        parts = []
        for b in ("g", "bp", "rp"):
            if f"{b}_transit_time" not in low:
                continue
            cs = {k: low.get(f"{b}_transit_{k}") for k in ("time", "mag", "flux", "flux_error")}
            sub = _explode(t, [c for c in cs.values() if c])
            sub.columns = [k for k, c in cs.items() if c]
            if "transit_id" in low:
                sub["transit_id"] = _explode(t, [low["transit_id"]]).iloc[:, 0].values
            sub["band"] = b.upper()
            parts.append(sub)
        if not parts:
            raise ValueError(f"epoch photometry: unrecognised columns {t.colnames}")
        df = pd.concat(parts, ignore_index=True)
    for c in ("rejected_by_photometry", "rejected_by_variability"):
        if c in df:
            df = df[~df[c].astype(str).str.lower().isin(("true", "1"))]
    df["band"] = df["band"].astype(str).str.upper().str.strip()
    if "mag" not in df and "flux" in df:
        df["mag"] = 25.6874 - 2.5 * np.log10(df["flux"])  # G zero point (DR3); only differences matter
    df["jd"], _ = to_jd(df["time"].values, "auto" if dz.get("time_format", "auto") == "auto" else dz["time_format"])
    return df[np.isfinite(df["jd"]) & np.isfinite(df["mag"])].reset_index(drop=True)


def attach_photometry(tr: pd.DataFrame, ph: pd.DataFrame | None) -> pd.DataFrame:
    """Add G (and BP-RP) per astrometric transit: by transit_id, else nearest time within 0.02 d."""
    tr = tr.copy()
    if ph is None or not len(ph):
        return tr
    for band, col in (("G", "G"), ("BP", "BP"), ("RP", "RP")):
        p = ph[ph["band"] == band]
        if not len(p):
            continue
        if "transit_id" in tr and "transit_id" in p:
            tr[col] = tr["transit_id"].astype(str).map(p.set_index(p["transit_id"].astype(str))["mag"].to_dict())
        else:
            pj = p["jd"].values
            o = np.argsort(pj)
            pj, pm = pj[o], p["mag"].values[o]
            k = np.clip(np.searchsorted(pj, tr["jd"].values), 1, len(pj) - 1)
            k = np.where(np.abs(pj[k - 1] - tr["jd"].values) < np.abs(pj[k] - tr["jd"].values), k - 1, k)
            tr[col] = np.where(np.abs(pj[k] - tr["jd"].values) < 0.02, pm[k], np.nan)
    if "BP" in tr and "RP" in tr:
        tr["C"] = tr["BP"] - tr["RP"]
    return tr
