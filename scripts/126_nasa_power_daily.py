#!/usr/bin/env python3
"""Fetch NASA POWER DAILY rainfall and temperature for every MSV sampling site.

Why daily when scripts/16_nasa_power.py already pulled monthly: the monthly pull
supports long-run normals and nothing finer. The agronomic variables that matter
for a maize-infecting virus -- when the rains start, how long the season runs,
how it is broken by dry spells -- are defined on daily rainfall and cannot be
recovered from monthly totals. A month is far longer than the window the standard
onset definitions test over (20 mm in 2 days, then no 7-day dry spell in 30).

This script only fetches and caches. The season variables are derived in
scripts/127_growing_season.py, so a change to a threshold does not mean refetching.

Input   data/processed/msv_metadata.csv  (lat_lon column, e.g. '10.6 N 4.8 W')
Cache   data/raw/climate/_daily/<lat>_<lon>.json.gz
Window  1981-01-01 to 2019-12-31, the same window as the monthly pull. POWER's
        record starts 1981-01-01; a 1979 start returns HTTP 422.
Params  PRECTOTCORR (bias-corrected precipitation, mm/day) and T2M (deg C).
        Held to two to keep the payload near 0.7 MB a site; the monthly file
        already carries humidity and the temperature extremes.
Rate    ~1 request/sec, the courtesy limit script 16 used.
"""
import csv, gzip, json, re, sys, time, urllib.request, urllib.parse
from pathlib import Path

ROOT  = Path(__file__).resolve().parent.parent
META  = ROOT / "data/processed/msv_metadata.csv"
CACHE = ROOT / "data/raw/climate/_daily"
PARAMS = ["PRECTOTCORR", "T2M"]
API = "https://power.larc.nasa.gov/api/temporal/daily/point"
START, END = "19810101", "20191231"

def parse_latlon(s):
    """'10.654 N 4.84 W' -> (10.654, -4.84). Returns None if unparseable.

    Same regex as script 16 so the two pulls key on an identical site list; a
    drift here would silently pair daily and monthly rows from different points.
    """
    m = re.match(r"^\s*([\d.]+)\s*([NS])\s+([\d.]+)\s*([EW])\s*$", s.strip())
    if not m:
        return None
    lat = float(m.group(1)) * (1 if m.group(2) == "N" else -1)
    lon = float(m.group(3)) * (1 if m.group(4) == "E" else -1)
    return (round(lat, 4), round(lon, 4))

def load_sites():
    per_acc, distinct = {}, {}
    with open(META) as fh:
        for r in csv.DictReader(fh):
            s = r["lat_lon"].strip()
            if not s:
                continue
            c = parse_latlon(s)
            if c is None:
                print(f"  ! unparseable lat_lon for {r['accession']}: {s!r}", file=sys.stderr)
                continue
            per_acc[r["accession"]] = c
            distinct[c] = True
    return per_acc, sorted(distinct)

def fetch_site(lat, lon):
    CACHE.mkdir(parents=True, exist_ok=True)
    cf = CACHE / f"{lat}_{lon}.json.gz"
    if cf.exists():
        return True
    q = urllib.parse.urlencode({
        "parameters": ",".join(PARAMS), "community": "AG",
        "latitude": lat, "longitude": lon,
        "start": START, "end": END, "format": "JSON"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(f"{API}?{q}", timeout=180) as r:
                raw = r.read()
            json.loads(raw.decode())          # parse before caching, so a truncated
                                              # body is refetched rather than stored
            with gzip.open(cf, "wb") as fh:
                fh.write(raw)
            return True
        except Exception as e:
            if attempt == 3:
                print(f"  ! {lat},{lon} failed: {e}", file=sys.stderr)
                return False
            time.sleep(5 * (attempt + 1))

def main():
    per_acc, distinct = load_sites()
    print(f"accessions with coordinates: {len(per_acc)}", flush=True)
    print(f"distinct coordinates to query: {len(distinct)}", flush=True)
    ok = fail = 0
    for i, (lat, lon) in enumerate(distinct, 1):
        if fetch_site(lat, lon):
            ok += 1
        else:
            fail += 1
        if i % 25 == 0:
            print(f"  fetched {i}/{len(distinct)}  (ok {ok}, failed {fail})", flush=True)
        time.sleep(1.0)
    print(f"done: {ok} sites cached, {fail} failed", flush=True)

if __name__ == "__main__":
    main()
