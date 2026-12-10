"""Fetch T CrB's rows (all columns) from DR4 bulk-server products into tcrb_paper/data/<Product>.parquet.

    PYTHONPATH=. python tcrb_paper/scripts/fetch_dr4.py [Product/Path ...]
"""
import logging
import sys
from pathlib import Path

from dr4triples.dayzero import cdn

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
SID = 1220110705972528512
OUT = Path(__file__).resolve().parents[1] / "data"
DEFAULT = [
    "Spectroscopy/RvsTwoBodyOrbit",
    "Spectroscopy/RvsEpochParametersSingle",
    "Spectroscopy/RvsEpochParametersDouble",
    "Spectroscopy/RvsTransitDescription",
    "Golden_sample/EpochAstrometryGoldenSample",
    "Bright_stars/BrightSourceEpochAstrometry",
    "Golden_sample/XpEpochSpectrumGoldenSample",
    "Golden_sample/EpochPhotometryCcdGoldenSample",
]
for p in sys.argv[1:] or DEFAULT:
    name = p.split("/")[-1]
    t = cdn.read_ranges(p, [(SID, SID + 1)], columns=[])   # columns=[] -> every column
    logging.info("%s: %d rows", name, len(t))
    if len(t):
        t.to_parquet(OUT / f"{name}.parquet")
