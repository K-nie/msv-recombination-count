#!/usr/bin/env python3
"""Are carriers of one breakpoint signature sampled closer together?

The coordinate counterpart of scripts/119. Table S1 exports country only, but
data/processed/msv_metadata.csv carries lat_lon for 807 of the 933 analysed
genomes at 634 distinct sites, so this uses real sampling points and great-circle
distance rather than country labels.

Null: the coordinates are permuted over the same genomes, which holds the class
sizes and the set of sites fixed. It does NOT control for the clade structure the
classes sit in; see results/tables/README_geo_concordance.md.

Writes results/tables/geo_distance_diagnostic.csv.
"""
import itertools
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
REPS, SEED, EARTH_KM = 2000, 11, 6371.0


def parse_lat_lon(text):
    """'10.654 N 4.84 W' -> (10.654, -4.84); None if unparseable."""
    if not isinstance(text, str):
        return None
    m = re.match(r"^\s*([\d.]+)\s*([NS])\s+([\d.]+)\s*([EW])\s*$", text.strip())
    if not m:
        return None
    lat = float(m.group(1)) * (1 if m.group(2) == "N" else -1)
    lon = float(m.group(3)) * (1 if m.group(4) == "E" else -1)
    return lat, lon


def load():
    meta = pd.read_csv(ROOT / "data/processed/msv_metadata.csv")
    s1 = pd.read_csv(ROOT / "results/tables/table_s1_accessions.csv")
    coord = {a: parse_lat_lon(s) for a, s in zip(meta.accession, meta.lat_lon)}
    # the strain column holds bare letters (A, B, F), not MSV-A
    return coord, dict(zip(s1.accession, s1.strain)), pd.read_csv(
        ROOT / "results/tables/event_clade_table_signature_exact.csv")


def classes(events, coord, strain, keep_strain=None, drop=0):
    out = []
    for _, row in events.iterrows():
        ids = [c.split("_")[0] for c in str(row.carriers).split(";") if c.strip()]
        ids = [i for i in ids if coord.get(i) is not None]
        if keep_strain is not None:
            ids = [i for i in ids if strain.get(i) == keep_strain]
        if len(ids) >= 2:
            out.append(ids)
    out.sort(key=len, reverse=True)
    return out[drop:]


def haversine_km(lat, lon, a, b):
    p1, p2 = np.radians(lat[a]), np.radians(lat[b])
    dphi = p2 - p1
    dlam = np.radians(lon[b] - lon[a])
    h = np.sin(dphi / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dlam / 2) ** 2
    return 2 * EARTH_KM * np.arcsin(np.sqrt(h))


def separation(cl, coord, label):
    """Median great-circle separation of within-class carrier pairs, against a
    null that permutes the coordinates over the same genomes. One-sided: the
    alternative is that same-class carriers are CLOSER than chance."""
    if len(cl) < 3:
        return dict(stratum=label, classes=len(cl), genomes=np.nan, pairs=np.nan,
                    median_km=np.nan, null_median_km=np.nan, ratio=np.nan, p_value=np.nan)
    genomes = sorted({i for ids in cl for i in ids})
    pos = {a: k for k, a in enumerate(genomes)}
    lat = np.array([coord[a][0] for a in genomes])
    lon = np.array([coord[a][1] for a in genomes])
    pairs = np.concatenate([np.array(list(itertools.combinations([pos[i] for i in ids], 2)))
                            for ids in cl])
    a, b = pairs[:, 0], pairs[:, 1]
    observed = float(np.median(haversine_km(lat, lon, a, b)))
    rng = np.random.default_rng(SEED)
    null = np.empty(REPS)
    for k in range(REPS):
        perm = rng.permutation(len(genomes))
        null[k] = np.median(haversine_km(lat[perm], lon[perm], a, b))
    return dict(stratum=label, classes=len(cl), genomes=len(genomes), pairs=len(pairs),
                median_km=round(observed), null_median_km=round(float(null.mean())),
                ratio=round(observed / float(null.mean()), 3),
                p_value=round((int(np.sum(null <= observed)) + 1) / (REPS + 1), 5))


def main():
    coord, strain, events = load()
    rows = []
    for label, kw in [("all classes", {}),
                      ("drop the largest class", dict(drop=1)),
                      ("drop the three largest", dict(drop=3)),
                      ("within strain A", dict(keep_strain="A")),
                      ("within strain A, drop largest", dict(keep_strain="A", drop=1)),
                      ("within strain B", dict(keep_strain="B"))]:
        rows.append(separation(classes(events, coord, strain, **kw), coord, label))
    table = pd.DataFrame(rows)
    out = ROOT / "results/tables/geo_distance_diagnostic.csv"
    table.to_csv(out, index=False)
    print(table.to_string(index=False))
    print(f"\nwrote {out.relative_to(ROOT)}")


if __name__ == "__main__":
    sys.exit(main())
