#!/usr/bin/env python3
"""Climate in each genome's own sampling year, not a 39-year mean.

scripts/123_climate_normals.py reduced the monthly POWER pull to 1981-2019
normals. A normal answers whether genomes from climatically different PLACES are
genetically separated. It cannot answer whether genomes sampled in a hot or wet
YEAR differ from genomes sampled at the same place in an ordinary one, because
every genome at a site carries the identical normal. This script computes the
same four variables over each accession's own collection year, and the anomaly
of that year against the site normal.

The anomaly is the variable that adds something: it is orthogonal to place by
construction, so a partial Mantel on it is not asking the geographic question a
second time.

Resolution is the calendar year, not the month. Of the 842 coordinate-bearing
accessions, 641 record a year only; a month-resolved window would discard them.

Inputs   data/raw/climate/power_monthly.csv     (scripts/16_nasa_power.py)
         data/processed/msv_metadata.csv        (year column)
Output   results/tables/climate_year_matched.csv
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
MON  = ROOT / "data/raw/climate/power_monthly.csv"
META = ROOT / "data/processed/msv_metadata.csv"
OUT  = ROOT / "results/tables/climate_year_matched.csv"
FILL = -999.0
LO, HI = 1981, 2019

def main():
    m = pd.read_csv(MON)
    n0 = len(m)
    for c in ["T2M", "T2M_MIN", "T2M_MAX", "PRECTOTCORR", "RH2M"]:
        m = m[m[c] > FILL + 1]
    if len(m) != n0:
        print(f"dropped {n0 - len(m)} rows carrying the POWER fill value")

    meta = pd.read_csv(META, dtype=str)
    yr = (meta[["accession", "year"]]
            .assign(year=lambda d: pd.to_numeric(d.year, errors="coerce"))
            .dropna(subset=["year"]))
    yr["year"] = yr.year.astype(int)
    yr = yr[(yr.year >= LO) & (yr.year <= HI)]
    print(f"accessions with a collection year inside {LO}-{HI}: {len(yr)}")

    # the four variables, computed the same way as script 123 so the normal and
    # the sampling-year value are on one scale and their difference is meaningful
    def reduce_block(g):
        return pd.Series({
            "t_mean":            g.T2M.mean(),
            "t_seasonal_range":  g.T2M.max() - g.T2M.min(),
            "precip_annual_mm":  g.PRECTOTCORR.mean() * 365.25,
            "rh_mean":           g.RH2M.mean()})

    per_year = (m.groupby(["accession", "year"], sort=False)
                  .apply(reduce_block, include_groups=False)
                  .reset_index())
    normals  = (m.groupby("accession", sort=False)
                  .apply(reduce_block, include_groups=False)
                  .reset_index())

    sampled = per_year.merge(yr, on=["accession", "year"], how="inner")
    out = sampled.merge(normals, on="accession", suffixes=("", "_normal"))
    # a site with a short monthly record would make a year's "normal" rest on
    # fewer than 39 years; count them so the caveat is a number, not a worry
    cov = m.groupby("accession").year.nunique()
    out["normal_years"] = out.accession.map(cov)

    for v in ["t_mean", "t_seasonal_range", "precip_annual_mm", "rh_mean"]:
        out[f"{v}_anom"] = (out[v] - out[f"{v}_normal"]).round(3)
        out[v] = out[v].round(3)
        out[f"{v}_normal"] = out[f"{v}_normal"].round(3)

    coords = m.groupby("accession")[["lat", "lon"]].first().reset_index()
    out = out.merge(coords, on="accession")
    cols = (["accession", "lat", "lon", "year", "normal_years"]
            + [f"{v}{s}" for v in ["t_mean", "t_seasonal_range",
                                   "precip_annual_mm", "rh_mean"]
               for s in ["", "_normal", "_anom"]])
    out[cols].sort_values("accession").to_csv(OUT, index=False)

    print(f"wrote {OUT}  ({len(out)} accessions)")
    print(f"normal rests on {out.normal_years.min()}-{out.normal_years.max()} years")
    for v in ["t_mean", "precip_annual_mm"]:
        a = out[f"{v}_anom"]
        print(f"  {v} anomaly: min {a.min():.2f}  median {a.median():.2f}  max {a.max():.2f}")

if __name__ == "__main__":
    main()
