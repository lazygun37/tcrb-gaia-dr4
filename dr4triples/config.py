from __future__ import annotations

import logging
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
log = logging.getLogger("dr4triples")


def load_config(path: str | Path | None = None) -> dict:
    path = Path(path) if path else ROOT / "config.yaml"
    with open(path) as fh:
        cfg = yaml.safe_load(fh)
    cfg["_root"] = path.resolve().parent
    return cfg


def root(cfg) -> Path:
    return Path(cfg["_root"])


def out_dir(cfg, release: str | None = None) -> Path:
    d = root(cfg) / cfg.get("output_dir", "output")
    if release:
        d = d / release
    d.mkdir(parents=True, exist_ok=True)
    return d


def setup_logging(cfg, name: str = "pipeline") -> None:
    logdir = out_dir(cfg) / "logs"
    logdir.mkdir(parents=True, exist_ok=True)
    fmt = "%(asctime)s %(levelname)s %(message)s"
    handlers = [logging.StreamHandler(), logging.FileHandler(logdir / f"{name}.log")]
    logging.basicConfig(level=logging.INFO, format=fmt, handlers=handlers, force=True)
    # pyvo/astropy are noisy about VOTable units
    logging.getLogger("astropy").setLevel(logging.WARNING)


def write_fits(df, path) -> None:
    """Write a DataFrame to FITS, folding text columns to ASCII."""
    import unicodedata

    import numpy as np
    from astropy.table import Table

    def asc(v):
        if v is None or (isinstance(v, float) and np.isnan(v)):
            return ""
        return unicodedata.normalize("NFKD", str(v)).encode("ascii", "replace").decode()

    d = df.copy()
    for c in d.columns:
        if d[c].dtype == object or str(d[c].dtype) in ("string", "str"):
            d[c] = d[c].map(asc)
    Table.from_pandas(d).write(path, overwrite=True)
