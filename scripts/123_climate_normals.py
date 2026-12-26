#!/usr/bin/env python3
"""Reduce the NASA POWER monthly pull to one climate vector per genome.

scripts/16_nasa_power.py fetched monthly T2M, T2M_MIN, T2M_MAX, PRECTOTCORR and
RH2M for 1981 to 2019 at every distinct sampling coordinate, 394,056 rows over
842 accessions, and nothing has used it since. This collapses it to the long-run
normals a distance matrix can be built from: the mean of each variable over all
months and years, plus the within-year seasonal range of temperature and the
annual precipitation total, which is what separates a Sahelian site from a
highland one more than the means do.

Genomes at the same coordinate share a climate vector by construction, because
POWER was queried once per distinct site and fanned back out.

Input   data/raw/climate/power_monthly.csv
Output  results/tables/climate_normals.csv
        accession,lat,lon,t_mean,t_seasonal_range,precip_annual_mm,rh_mean
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "data/raw/climate/power_monthly.csv"
OUT = ROOT / "results/tables/climate_normals.csv"
FILL = -999.0          # POWER's missing-value code


def main():
    d = pd.read_csv(SRC)
    before = len(d)
    for c in ["T2M", "T2M_MIN", "T2M_MAX", "PRECTOTCORR", "RH2M"]:
        d.loc[d[c] <= FILL, c] = pd.NA
    d = d.dropna(subset=["T2M", "PRECTOTCORR", "RH2M"])
    print(f"  rows {before} -> {len(d)} after dropping POWER fill values")

    # monthly climatology per site, then the summaries
    monthly = (d.groupby(["accession", "lat", "lon", "month"], as_index=False)
                 .agg(T2M=("T2M", "mean"), PRECTOTCORR=("PRECTOTCORR", "mean"),
                      RH2M=("RH2M", "mean")))
    g = monthly.groupby(["accession", "lat", "lon"], as_index=False)
    out = g.agg(t_mean=("T2M", "mean"),
                t_month_min=("T2M", "min"),
                t_month_max=("T2M", "max"),
                precip_month_mean=("PRECTOTCORR", "mean"),
                rh_mean=("RH2M", "mean"))
    out["t_seasonal_range"] = (out.t_month_max - out.t_month_min).round(2)
    # POWER PRECTOTCORR monthly is mm/day; 365.25/12 days to the mean month
    out["precip_annual_mm"] = (out.precip_month_mean * 365.25).round(1)
    out = out[["accession", "lat", "lon", "t_mean", "t_seasonal_range",
               "precip_annual_mm", "rh_mean"]]
    out["t_mean"] = out.t_mean.round(2)
    out["rh_mean"] = out.rh_mean.round(2)
    out.to_csv(OUT, index=False)
    print(f"  accessions: {out.accession.nunique()}, distinct sites: "
          f"{out[['lat','lon']].drop_duplicates().shape[0]}")
    print(out.describe().loc[["min", "50%", "max"]].round(2).to_string())
    print(f"\nwrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    sys.exit(main())
