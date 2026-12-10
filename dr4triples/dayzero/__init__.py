"""Day-zero DR4 run on a short list of high-impact systems (see ../../dayzero.yaml).

    python -m dr4triples dayzero --release gaiadr4            fetch + analyse + report
    python -m dr4triples dayzero --release gaiadr4 --offline  re-analyse cached downloads only
    python -m dr4triples dayzero-sim                          dress rehearsal on simulated epochs
"""
from __future__ import annotations

import logging
from pathlib import Path

import yaml

from ..config import root

log = logging.getLogger("dr4triples")


def load_dz(cfg, path: str | Path | None = None) -> dict:
    p = Path(path) if path else root(cfg) / "dayzero.yaml"
    with open(p) as fh:
        dz = yaml.safe_load(fh)
    for t in dz["targets"]:
        t["slug"] = t["name"].replace(" ", "_").replace("+", "p").replace("/", "_")
        t["dr3_source_id"] = int(t["dr3_source_id"])
    return dz


def complete(d: Path) -> tuple[bool, list[str]]:
    """True if every target (not neighbour) has its DataLink products. Returns (ok, missing names)."""
    import json

    import pandas as pd

    cone_f, st_f = d / "cone.csv", d / "datalink" / "_status.json"
    if not cone_f.exists() or not st_f.exists():
        return False, ["(no downloads yet)"]
    cone = pd.read_csv(cone_f)
    st = json.loads(st_f.read_text())
    tg = cone[cone["is_target"]]

    def have(r):
        sid = str(int(r["source_id"]))
        if st.get(sid) in ("ok", "cached"):
            return True
        sd = d / "datalink" / sid  # bulk-server files (dayzero-cdn): astrometry only exists for G < 16
        need = ["CDN_EPOCH_PHOTOMETRY.parquet"] + (["CDN_EPOCH_ASTROMETRY.parquet"] if r["phot_g_mean_mag"] < 16 else [])
        return all((sd / f).exists() for f in need)

    missing = [r["target"] for _, r in tg.iterrows() if not have(r)]
    return not missing, missing


def run(cfg, release: str, service: str | None = None, offline: bool = False,
        tiers: tuple[int, ...] = (1, 2), dz_path=None, out=None) -> Path:
    """Fetch (unless offline), analyse and report. Returns the report path."""
    from ..config import out_dir
    from . import analyse, fetch, report

    dz = load_dz(cfg, dz_path)
    dz["targets"] = [t for t in dz["targets"] if int(t.get("tier", 1)) in tiers]
    d = Path(out) if out else out_dir(cfg, release) / "dayzero"
    d.mkdir(parents=True, exist_ok=True)
    gaia = None
    if not offline:
        from ..tap import Gaia
        gaia = Gaia(cfg, release, service)
        fetch.fetch_all(cfg, dz, gaia, d)
    res = analyse.analyse_all(cfg, dz, release, d, gaia)
    return report.write(cfg, dz, release, d, res)
