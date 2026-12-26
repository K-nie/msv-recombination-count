#!/usr/bin/env python3
"""Check every cached daily POWER file parses and covers the whole window.

scripts/126 writes the gzip in place, so a file whose download was cut short
stays on disk and is skipped on the next run, because the fetch tests only
whether the path exists. This finds those files. Run it after the fetch and
before anything reads the cache; delete what it names and rerun the fetch.
"""
import gzip, json, sys
from pathlib import Path

CACHE = Path(__file__).resolve().parent.parent / "data/raw/climate/_daily"
EXPECT_DAYS = 14244          # 1981-01-01 to 2019-12-31
PARAMS = ["PRECTOTCORR", "T2M"]

def main():
    files = sorted(CACHE.glob("*.json.gz"))
    print(f"cached files: {len(files)}")
    bad = []
    short = []
    fill = []
    for f in files:
        try:
            with gzip.open(f, "rb") as fh:
                d = json.loads(fh.read().decode())
            p = d["properties"]["parameter"]
            for k in PARAMS:
                if k not in p:
                    raise KeyError(k)
            n = len(p["PRECTOTCORR"])
            if n != EXPECT_DAYS:
                short.append((f.name, n))
            nf = sum(1 for v in p["PRECTOTCORR"].values() if v <= -900)
            if nf:
                fill.append((f.name, nf))
        except Exception as e:
            bad.append((f.name, type(e).__name__))
    print(f"unreadable: {len(bad)}")
    for n, e in bad[:20]:
        print(f"  {n}  {e}")
    print(f"wrong day count: {len(short)}")
    for n, k in short[:20]:
        print(f"  {n}  {k} days")
    print(f"carrying the POWER fill value: {len(fill)}")
    for n, k in fill[:20]:
        print(f"  {n}  {k} days")
    sys.exit(1 if (bad or short) else 0)

if __name__ == "__main__":
    main()
