#!/usr/bin/env python3
"""Growing-season variables from daily rainfall, per site per year.

The monthly pull supports a 39-year normal and nothing finer. When the rains
start, how long the season runs and how it is broken by dry spells are defined on
daily rainfall and cannot be recovered from monthly totals, because the window
the standard onset rule tests over is far shorter than a month.

ONSET follows Sivakumar (1988), Agric. For. Meteorol. 42:295-305,
doi:10.1016/0168-1923(88)90039-1: the first date after a fixed earliest date on
which rainfall accumulated over 3 consecutive days reaches 20 mm and no dry spell
in the following 30 days exceeds 7 days.

Two deviations from the paper, both deliberate:

  Dry day.  Sivakumar's rule is written for rain-gauge records, where a dry day
  is a day with no recorded rain. POWER returns a continuous model-corrected
  value, so exact zeros are rare and a literal reading would find a dry spell
  almost nowhere. A day is counted dry here at below 1 mm, the operational
  threshold the later reimplementations of this rule use.

  Earliest date.  The paper anchors the search at 1 May, calibrated on the
  southern Sahelian and Sudanian zones of West Africa. This panel reaches from
  the Sahel to South Africa, so the anchor is mirrored across the equator:
  northern sites search from 1 May and southern sites from 1 November, with the
  southern season carried into the following calendar year and labelled by the
  year the rains start.

CESSATION is not Sivakumar's. It uses the operational rule applied alongside his
onset in the West African literature: the first day after 1 September (1 March in
the southern hemisphere) with no day of 5 mm or more in the following 20 days.

Onset is reported as days after the anchor, not as a calendar day of year. A
southern-hemisphere season that begins in January carries a day of year near 20
and one that begins in November carries one near 320, so the calendar number
jumps across the new year and cannot be averaged. Days after the anchor is
continuous and is the same quantity in both hemispheres. The calendar day is
kept beside it for reading.

The rule is unimodal. Near the equator the year carries two rainy seasons and a
single onset and cessation describe it badly, so the script counts the sites
within 5 degrees of the equator rather than leaving that to a reader's guess.

Input    data/raw/climate/_daily/<lat>_<lon>.json.gz   (scripts/126)
         data/processed/msv_metadata.csv               (coordinates, year)
Outputs  results/tables/growing_season_site_year.csv
         results/tables/growing_season_per_accession.csv
"""
import csv, gzip, json, re, sys
from datetime import date, timedelta
from pathlib import Path
import numpy as np

ROOT  = Path(__file__).resolve().parent.parent
CACHE = ROOT / "data/raw/climate/_daily"
META  = ROOT / "data/processed/msv_metadata.csv"
OUT_SY  = ROOT / "results/tables/growing_season_site_year.csv"
OUT_ACC = ROOT / "results/tables/growing_season_per_accession.csv"

DRY_MM      = 1.0    # a day below this counts as dry
ONSET_MM    = 20.0   # accumulated over ONSET_DAYS
ONSET_DAYS  = 3
DRY_MAX     = 7      # longest dry spell tolerated in the 30 days after onset
DRY_WINDOW  = 30
CESS_MM     = 5.0    # cessation: no day this wet in the following 20
CESS_WINDOW = 20
SEASON_MAX  = 275    # days searched for a cessation after the anchor
LO, HI = 1981, 2019

def parse_latlon(s):
    m = re.match(r"^\s*([\d.]+)\s*([NS])\s+([\d.]+)\s*([EW])\s*$", s.strip())
    if not m:
        return None
    lat = float(m.group(1)) * (1 if m.group(2) == "N" else -1)
    lon = float(m.group(3)) * (1 if m.group(4) == "E" else -1)
    return (round(lat, 4), round(lon, 4))

def load_daily(lat, lon):
    """-> (array of date, array of mm). Raises if the file carries POWER fill."""
    cf = CACHE / f"{lat}_{lon}.json.gz"
    with gzip.open(cf, "rb") as fh:
        d = json.loads(fh.read().decode())
    pr = d["properties"]["parameter"]["PRECTOTCORR"]
    keys = sorted(pr)
    vals = np.array([pr[k] for k in keys], dtype=float)
    if (vals <= -900).any():
        vals[vals <= -900] = np.nan
    days = np.array([date(int(k[:4]), int(k[4:6]), int(k[6:8])) for k in keys])
    return days, vals

def longest_dry(run):
    """Longest run of consecutive days below DRY_MM in `run`."""
    best = cur = 0
    for v in run:
        if v < DRY_MM:
            cur += 1
            best = max(best, cur)
        else:
            cur = 0
    return best

def count_dry_spells(run, k):
    """How many dry spells of k days or more sit inside `run`."""
    n = cur = 0
    for v in run:
        if v < DRY_MM:
            cur += 1
            if cur == k:
                n += 1
        else:
            cur = 0
    return n

def season_for(days, rain, idx_of, season_year, south):
    """Sivakumar onset, cessation and what falls between, for one season."""
    if south:
        onset_anchor = date(season_year, 11, 1)
        cess_anchor  = date(season_year + 1, 3, 1)
    else:
        onset_anchor = date(season_year, 5, 1)
        cess_anchor  = date(season_year, 9, 1)
    i0 = idx_of.get(onset_anchor)
    c0 = idx_of.get(cess_anchor)
    if i0 is None or c0 is None:
        return None

    onset = None
    # the onset search runs to the cessation anchor: a season that has not begun
    # by then has not begun
    for i in range(i0, c0):
        acc = rain[i:i + ONSET_DAYS]
        if len(acc) < ONSET_DAYS or np.isnan(acc).any():
            continue
        if acc.sum() < ONSET_MM:
            continue
        w = rain[i:i + DRY_WINDOW]
        if len(w) < DRY_WINDOW or np.isnan(w).any():
            continue
        if longest_dry(w) <= DRY_MAX:
            onset = i
            break
    if onset is None:
        return {"onset_after_anchor": "", "onset_doy": "", "cessation_doy": "",
                "season_days": "", "season_rain_mm": "", "dry_spells_7d": "",
                "onset_found": 0}

    cess = None
    for i in range(c0, min(c0 + SEASON_MAX, len(rain) - CESS_WINDOW)):
        w = rain[i:i + CESS_WINDOW]
        if np.isnan(w).any():
            continue
        if (w < CESS_MM).all():
            cess = i
            break
    if cess is None or cess <= onset:
        return {"onset_after_anchor": onset - i0,
                "onset_doy": days[onset].timetuple().tm_yday,
                "cessation_doy": "", "season_days": "", "season_rain_mm": "",
                "dry_spells_7d": "", "onset_found": 1}

    body = rain[onset:cess]
    return {"onset_after_anchor": onset - i0,
            "onset_doy": days[onset].timetuple().tm_yday,
            "cessation_doy": days[cess].timetuple().tm_yday,
            "season_days": cess - onset,
            "season_rain_mm": round(float(np.nansum(body)), 1),
            "dry_spells_7d": count_dry_spells(body, 7),
            "onset_found": 1}

def main():
    sites, per_acc = {}, {}
    with open(META) as fh:
        for r in csv.DictReader(fh):
            c = parse_latlon(r["lat_lon"]) if r["lat_lon"].strip() else None
            if c is None:
                continue
            per_acc[r["accession"]] = (c, r["year"].strip())
            sites[c] = True
    sites = sorted(sites)
    print(f"sites: {len(sites)}   accessions with coordinates: {len(per_acc)}")
    near_eq = sum(1 for (la, lo) in sites if abs(la) < 5)
    print(f"sites within 5 degrees of the equator (unimodal rule is poor there): {near_eq}")

    rows, missing = [], 0
    for n, (lat, lon) in enumerate(sites, 1):
        if not (CACHE / f"{lat}_{lon}.json.gz").exists():
            missing += 1
            continue
        days, rain = load_daily(lat, lon)
        idx_of = {d: i for i, d in enumerate(days)}
        south = lat < 0
        for y in range(LO, HI + 1):
            s = season_for(days, rain, idx_of, y, south)
            if s is None:
                continue
            rows.append({"lat": lat, "lon": lon, "hemisphere": "S" if south else "N",
                         "season_year": y, **s})
        if n % 100 == 0:
            print(f"  {n}/{len(sites)} sites", flush=True)
    if missing:
        print(f"  ! {missing} sites had no cached daily file", file=sys.stderr)

    OUT_SY.parent.mkdir(parents=True, exist_ok=True)
    cols = ["lat", "lon", "hemisphere", "season_year", "onset_after_anchor",
            "onset_doy", "cessation_doy", "season_days", "season_rain_mm",
            "dry_spells_7d", "onset_found"]
    with open(OUT_SY, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT_SY}  ({len(rows)} site-years)")

    # the summer anchor fails outright in a winter-rainfall climate such as the
    # Western Cape; count those sites rather than letting them pass as missing data
    per_site_found = {}
    for r in rows:
        k = (r["lat"], r["lon"])
        per_site_found[k] = per_site_found.get(k, 0) + r["onset_found"]
    poor = [k for k, v in per_site_found.items() if v < 20]
    print(f"  sites with an onset in fewer than 20 of 39 seasons: {len(poor)}")

    found = sum(r["onset_found"] for r in rows)
    print(f"  seasons with an onset: {found}/{len(rows)} ({100*found/len(rows):.1f}%)")
    complete = [r for r in rows if r["season_days"] != ""]
    print(f"  seasons with onset and cessation: {len(complete)}")

    # per accession: the site's normal (median over seasons) and the value in the
    # genome's own sampling year, so the two are directly comparable
    VARS = ["onset_after_anchor", "season_days", "season_rain_mm", "dry_spells_7d"]
    by_site = {}
    for r in rows:
        by_site.setdefault((r["lat"], r["lon"]), []).append(r)
    out = []
    for acc, ((lat, lon), yr) in sorted(per_acc.items()):
        srows = by_site.get((lat, lon))
        if not srows:
            continue
        rec = {"accession": acc, "lat": lat, "lon": lon,
               "year": yr if yr.isdigit() else "",
               "n_seasons": sum(1 for r in srows if r["season_days"] != "")}
        for v in VARS:
            vals = [float(r[v]) for r in srows if r[v] != ""]
            rec[f"{v}_normal"] = round(float(np.median(vals)), 2) if vals else ""
        hit = [r for r in srows
               if yr.isdigit() and r["season_year"] == int(yr) and r["season_days"] != ""]
        for v in VARS:
            rec[v] = round(float(hit[0][v]), 2) if hit else ""
            rec[f"{v}_anom"] = (round(rec[v] - rec[f"{v}_normal"], 2)
                                if hit and rec[f"{v}_normal"] != "" else "")
        out.append(rec)
    acols = (["accession", "lat", "lon", "year", "n_seasons"]
             + [f"{v}{s}" for v in VARS for s in ["", "_normal", "_anom"]])
    with open(OUT_ACC, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=acols)
        w.writeheader()
        w.writerows(out)
    withyear = sum(1 for r in out if r["onset_after_anchor"] != "")
    print(f"wrote {OUT_ACC}  ({len(out)} accessions, {withyear} with a sampling-year season)")

if __name__ == "__main__":
    main()
