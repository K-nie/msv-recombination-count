#!/usr/bin/env python3
"""Fetch NASA POWER monthly climate for every MSV sampling coordinate.

Analysis 3 (notes/07_cooccurrence.md) showed MSV-A and the maize-occurring
sister lineage are sympatric. That is a spatial result only; whether the two
lineages co-occur in the same season (which gates co-infection) needs the
climate at each sampling point. This pulls monthly temperature, precipitation
and humidity (1979-2019) from the POWER point API for each DISTINCT coordinate,
then expands back to one row per accession per month.

Deduplication: many accessions share a coordinate string. We query each distinct
(rounded) coordinate once and fan the result back out, so accessions at the same
site repeat identical climate values (as the brief specifies).

Input   data/processed/msv_metadata.csv  (lat_lon column, e.g. '10.6 N 4.8 W')
Output  data/raw/climate/power_monthly.csv
        columns accession,lat,lon,year,month,T2M,T2M_MIN,T2M_MAX,PRECTOTCORR,RH2M
Cache   data/raw/climate/_cache/<lat>_<lon>.json  (so reruns skip fetched sites)

Rate-limited to ~1 request/sec. Stdlib only.
"""
import csv, json, re, sys, time, urllib.request, urllib.parse
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
META  = ROOT / "data/processed/msv_metadata.csv"
OUT   = ROOT / "data/raw/climate/power_monthly.csv"
CACHE = ROOT / "data/raw/climate/_cache"
PARAMS = ["T2M", "T2M_MIN", "T2M_MAX", "PRECTOTCORR", "RH2M"]
API = "https://power.larc.nasa.gov/api/temporal/monthly/point"
# The brief asks for 1979-2019. POWER's monthly collection does not go that far
# back: a 1979 start returns HTTP 422, "Your start date out of range. The data
# starts at 1981/01/01." So the window is 1981-2019. Deviation is deliberate and
# forced by the data source, not a typo -- see README_climate.md.
START, END = 1981, 2019

def parse_latlon(s):
    """'10.654 N 4.84 W' -> (10.654, -4.84). Returns None if unparseable."""
    s = s.strip()
    m = re.match(r"^\s*([\d.]+)\s*([NS])\s+([\d.]+)\s*([EW])\s*$", s)
    if not m:
        return None
    lat = float(m.group(1)) * (1 if m.group(2) == "N" else -1)
    lon = float(m.group(3)) * (1 if m.group(4) == "E" else -1)
    return (round(lat, 4), round(lon, 4))

def load_sites():
    """accession -> (lat, lon); plus distinct coord set."""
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
    cf = CACHE / f"{lat}_{lon}.json"
    if cf.exists():
        return json.loads(cf.read_text())
    q = urllib.parse.urlencode({
        "parameters": ",".join(PARAMS), "community": "AG",
        "latitude": lat, "longitude": lon,
        "start": START, "end": END, "format": "JSON"})
    url = f"{API}?{q}"
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                data = json.loads(r.read().decode())
            cf.write_text(json.dumps(data))
            return data
        except Exception as e:
            if attempt == 3:
                print(f"  ! {lat},{lon} failed: {e}", file=sys.stderr)
                return None
            time.sleep(3 * (attempt + 1))

def site_monthly(data):
    """POWER monthly JSON -> {(year,month): {param: value}}; skips the ANN=13 field."""
    p = data.get("properties", {}).get("parameter", {})
    out = {}
    for param, series in p.items():
        for ym, val in series.items():
            if ym.endswith("13"):          # POWER annual aggregate, not a month
                continue
            y, m = int(ym[:4]), int(ym[4:6])
            out.setdefault((y, m), {})[param] = val
    return out

def main():
    per_acc, distinct = load_sites()
    print(f"accessions with coordinates: {len(per_acc)}")
    print(f"distinct coordinates to query: {len(distinct)}")

    site_cache = {}
    for i, (lat, lon) in enumerate(distinct, 1):
        data = fetch_site(lat, lon)
        if data is not None:
            site_cache[(lat, lon)] = site_monthly(data)
        if i % 25 == 0:
            print(f"  fetched {i}/{len(distinct)} sites")
        time.sleep(1.0)                    # ~1 req/sec courtesy limit

    OUT.parent.mkdir(parents=True, exist_ok=True)
    nrows = 0
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["accession", "lat", "lon", "year", "month"] + PARAMS)
        for acc, (lat, lon) in per_acc.items():
            months = site_cache.get((lat, lon))
            if not months:
                continue
            for (y, m) in sorted(months):
                vals = months[(y, m)]
                w.writerow([acc, lat, lon, y, m] + [vals.get(p, "") for p in PARAMS])
                nrows += 1
    print(f"wrote {OUT}  ({nrows} rows)")

if __name__ == "__main__":
    main()
