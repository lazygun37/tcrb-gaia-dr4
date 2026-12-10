"""Which Gaia DR4 products contain T CrB?  Lists every product on the DR4 bulk-download server and looks for
T CrB's source_id in each (row-group statistics only, so only the overlapping row groups are read).

    PYTHONPATH=. python -u tcrb_paper/scripts/catalogue_scan.py list    # -> data/catalogue_scan/products.json
    PYTHONPATH=. python -u tcrb_paper/scripts/catalogue_scan.py scan    # -> data/catalogue_scan/<product>.parquet + scan.json
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import requests

S3 = "https://gaia-dr4.eu-1.cdn77-storage.com"
CDN = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"
OUT = Path(__file__).resolve().parents[1] / "data/catalogue_scan"
SID = 1220110705972528512
SKIP_TOP = {"Solar_system", "Simulation"}       # no stellar source_ids


def ls(prefix: str) -> list[str]:
    t = requests.get(f"{S3}/?prefix={prefix}&delimiter=/", timeout=60).text
    if "<IsTruncated>true" in t:
        print(f"  (listing of {prefix} truncated; only first page used)")
    return [x for x in re.findall(r"<Prefix>([^<]*)</Prefix>", t) if x != prefix] + re.findall(r"<Key>([^<]*)</Key>", t)


def sizes(product: str) -> list[tuple[str, int]] | None:
    r = requests.get(CDN + product + "/_data_file_sizes.txt", timeout=60)
    if r.status_code != 200 or "parquet" not in r.text:
        return None
    out = []
    for line in r.text.splitlines():
        p = line.split()
        if p and p[0].endswith(".parquet"):
            out.append((p[0], int(p[1]) if len(p) > 1 else 0))
    return out


def list_products():
    prods = {}
    stack = [x for x in ls("Gaia/gdr4/") if x.endswith("/") and x.split("/")[-2] not in SKIP_TOP]
    while stack:
        d = stack.pop(0)
        name = d.replace("Gaia/gdr4/", "").rstrip("/")
        s = sizes(name)
        if s is not None:
            prods[name] = {"n_files": len(s), "partitioned": any("region=" in f for f, _ in s),
                           "GB": round(sum(b for _, b in s) / 1e9, 3)}
            print(f"{name:65s} {prods[name]}", flush=True)
        elif name.count("/") < 3:
            stack += [x for x in ls(d) if x.endswith("/") and not x.rstrip("/").endswith("data")]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "products.json").write_text(json.dumps(prods, indent=1))
    print(len(prods), "products")


def scan(max_unpartitioned_files=400):
    from dr4triples.dayzero import cdn
    prods = json.loads((OUT / "products.json").read_text())
    res = {}
    for name, v in prods.items():
        if not v["partitioned"] and v["n_files"] > max_unpartitioned_files:
            res[name] = {"status": f"skipped: {v['n_files']} unpartitioned files"}
            print(f"{name:65s} SKIPPED ({v['n_files']} unpartitioned files)", flush=True)
            continue
        try:
            t = cdn.read_ranges(name, [(SID, SID + 1)], columns=["source_id"], workers=8)
            n = len(t)
            if n:
                full = cdn.read_ranges(name, [(SID, SID + 1)], columns=[], workers=8)
                full.to_parquet(OUT / (name.replace("/", "__") + ".parquet"))
            res[name] = {"status": "ok", "rows": n}
        except Exception as e:  # noqa: BLE001  (e.g. no source_id column)
            res[name] = {"status": f"error: {type(e).__name__}: {str(e)[:120]}"}
            n = None
        print(f"{name:65s} {'rows=' + str(n) if n is not None else res[name]['status']}", flush=True)
        (OUT / "scan.json").write_text(json.dumps(res, indent=1))
    hits = {k: v["rows"] for k, v in res.items() if v.get("rows")}
    print("\nT CrB found in:", json.dumps(hits, indent=1))


if __name__ == "__main__":
    {"list": list_products, "scan": scan}[sys.argv[1]]()
