"""Fetch the full AAVSO record of T CrB from the public VSX interface (no login needed).

Writes lightcurves/raw/T_CrB/aavso_<jd0>_<jd1>.txt in 360-d chunks, aligned with the existing DR4-window chunks
(JD 2456800-2458960, from lightcurves/fetch_aavso.py) and extending them back to JD 2400000 (1853) and forward to
today. Chunks already on disk are skipped. Same endpoint, User-Agent and pacing as lightcurves/fetch_aavso.py.

    python tcrb_paper/scripts/fetch_aavso_tcrb.py
"""
import sys
import time
from pathlib import Path

from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lightcurves"))
from fetch_aavso import get  # noqa: E402

OUT = Path(__file__).resolve().parents[2] / "lightcurves/raw/T_CrB"
JD_NOW = int(Time.now().jd) + 1
STEP = 360
BEFORE = [(a, a + STEP) for a in range(2456800 - STEP, 2400000 - STEP, -STEP)]
AFTER = [(a, a + STEP) for a in range(2458960, JD_NOW, STEP)]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for a, b in sorted(BEFORE + AFTER):
        f = OUT / f"aavso_{a}_{b}.txt"
        if f.exists():
            continue
        try:
            txt = get("T CrB", a, b)
        except Exception as e:  # noqa: BLE001
            print(a, b, "ERROR", e, flush=True)
            time.sleep(10)
            continue
        if not txt.startswith("JD@@@"):
            txt = "JD@@@mag\n"
        f.write_text(txt)
        print(a, b, max(txt.count("\n") - 1, 0), flush=True)
        time.sleep(3.0)


if __name__ == "__main__":
    main()
