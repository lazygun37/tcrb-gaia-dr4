"""Fetch AAVSO photometry (VSX api.delim) over the DR4 window for every target in targets.csv.
raw/<key>/aavso_<jd0>_<jd1>.txt, yearly chunks; tries each ';'-separated identifier in 'aavso'.
Skips chunks already on disk. Log: raw/fetch_log.csv. Usage: python fetch_aavso.py [key ...]"""
import os
import re
import sys
import time
import urllib.parse
import urllib.request
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
URL = "https://vsx.aavso.org/index.php?view=api.delim&ident={}&fromjd={}&tojd={}&delimiter=@@@"
CHUNKS = [(a, a + 360) for a in range(2456800, 2458960, 360)]


def get(ident, a, b, tries=5):
    """GET with backoff: the server answers rapid request series with HTTP 405 (throttling)."""
    req = urllib.request.Request(URL.format(urllib.parse.quote(ident), a, b),
                                 headers={"User-Agent": "python-research-client"})
    for k in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                return r.read().decode("utf-8", "replace")
        except Exception:                                    # noqa: BLE001
            if k == tries - 1:
                raise
            time.sleep(30 * (k + 1))


def idents(s):
    """';'-separated identifiers, plus AAVSO spelling without a leading zero (V0357 Mus -> V357 Mus)."""
    out = []
    for x in s.split(";"):
        out.append(x)
        y = re.sub(r"^V0+(\d)", r"V\1", x)
        if y != x:
            out.append(y)
    return out


def main(keys=None):
    t = pd.read_csv(os.path.join(HERE, "targets.csv"))
    log = []
    for r in t.itertuples():
        if keys and r.key not in keys:
            continue
        d = os.path.join(HERE, "raw", r.key)
        os.makedirs(d, exist_ok=True)
        used, nobs = None, 0
        for ident in idents(r.aavso):
            nobs = 0
            for a, b in CHUNKS:
                f = os.path.join(d, f"aavso_{a}_{b}.txt")
                if not os.path.exists(f):
                    try:
                        txt = get(ident, a, b)
                    except Exception as e:                       # noqa: BLE001
                        print(r.key, ident, a, "ERROR", e, flush=True)
                        time.sleep(5)
                        continue
                    if not txt.startswith("JD@@@"):
                        txt = "JD@@@mag\n"                       # no data / unknown ident
                    open(f, "w").write(txt)
                    time.sleep(3.0)
                nobs += max(sum(1 for _ in open(f)) - 1, 0)
            if nobs > 0:
                used = ident
                break
            for a, b in CHUNKS:                                 # empty: retry with next alias
                f = os.path.join(d, f"aavso_{a}_{b}.txt")
                if os.path.exists(f):
                    os.remove(f)
        log.append(dict(key=r.key, ident=used, n_obs=nobs))
        print(r.key, used, nobs, flush=True)
    pd.DataFrame(log).to_csv(os.path.join(HERE, "raw", "fetch_log.csv"), index=False)


if __name__ == "__main__":
    main(sys.argv[1:] or None)
