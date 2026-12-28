#!/usr/bin/env python3
"""Supplementary Table S1: one row per genome in the 933-genome alignment.

    python3 scripts/74_table_s1_accessions.py

Headers look like <accession>_<strain>_<clade>_<host>. They are read from the
right, because RefSeq accessions carry their own underscore (NC_075135), and a
split from the left reads that genome's strain as "075135".

Country is country_raw and the collection year is year from
data/processed/msv_metadata.csv; where year is empty the first four characters
of coll_date are used. Both stay empty where the record has neither.
"""
import csv
import re
from collections import Counter

ALN = "data/processed/msv_935.aln.fasta"
META = "data/processed/msv_metadata.csv"
OUT = "results/tables/table_s1_accessions.csv"

with open(ALN) as fh:
    headers = [line[1:].strip() for line in fh if line.startswith(">")]

with open(META, newline="") as fh:
    meta = {r["accession"]: r for r in csv.DictReader(fh)}

rows = []
for h in headers:
    f = h.split("_")
    host, strain_field = f[-1], f[-3]
    accession = "_".join(f[:-3])
    m = re.fullmatch(r"MSV([A-K])", strain_field)
    strain = m.group(1) if m else "unassigned"
    if accession not in meta:
        raise SystemExit(f"{accession} is not in {META}")
    r = meta[accession]
    year = r["year"].strip() or r["coll_date"].strip()[:4]
    rows.append({"accession": accession, "strain": strain,
                 "host": "" if host == "NA" else host,
                 "country": r["country_raw"].strip(),
                 "collection_year": year})

if len({r["accession"] for r in rows}) != len(rows):
    raise SystemExit("duplicate accessions in the alignment")

with open(OUT, "x", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["accession", "strain", "host", "country", "collection_year"])
    w.writeheader()
    w.writerows(rows)

print(f"wrote {OUT}: {len(rows)} rows")
for s, n in Counter(r["strain"] for r in rows).most_common():
    print(f"  {s}\t{n}")
print(f"rows with a country: {sum(1 for r in rows if r['country'])}")
print(f"rows with a year:    {sum(1 for r in rows if r['collection_year'])}")
bad = [r["collection_year"] for r in rows if r["collection_year"] and not re.fullmatch(r"\d{4}", r["collection_year"])]
print(f"years that are not four digits: {len(bad)} {sorted(set(bad))[:10]}")
