"""Epoch XP spectra + epoch photometry of the XP template stars (and T CrB's epoch photometry).

Templates chosen from DR4 GaiaSource + ApXp within 4 deg of T CrB (G 7.5-10.5, RUWE < 1.4):
M giants with Teff_gspphot 3430-3820 K, log g < 1.6, A_G < 0.3; hot: the only two A stars (8500, 9800 K).

    PYTHONPATH=. python tcrb_paper/scripts/fetch_templates.py
"""
from pathlib import Path

from dr4triples.dayzero import cdn

OUT = Path(__file__).resolve().parents[1] / "data/templates"
OUT.mkdir(parents=True, exist_ok=True)
GIANTS = [1317188786611600896, 1303065868991275776, 1315387271169357568, 1317105704764463488,
          1317250771579699456, 1220138880957883520, 1218995148346916480, 1206360557153028352, 1316438404285753600]
HOT = [1218376741774892288, 1320100430841116672]
TCRB = 1220110705972528512
ids = GIANTS + HOT
xp = cdn.read_ranges("Golden_sample/XpEpochSpectrumGoldenSample", [(s, s + 1) for s in ids], columns=[])
xp.to_parquet(OUT / "xp_epoch.parquet")
ph = cdn.read_ranges("Photometry/EpochPhotometry", [(s, s + 1) for s in ids + [TCRB]], columns=[])
ph.to_parquet(OUT / "epoch_photometry.parquet")
print(xp.groupby("source_id").size().to_dict())
print(ph.shape, list(ph.columns))
