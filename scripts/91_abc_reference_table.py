#!/usr/bin/env python3
"""
Reference table for the ABC combination of the n = 933 known-truth screens
(notes/30 section 4), plus the same summaries for the real screen.

One row per screen with its true topology-change count K and three summaries
computed the same way for simulated and real output, from the per-child 3SEQ
rows (first breakpoint cell, two-breakpoint rows only, as scripts/22 group()
and scripts/68 group_real() count them):

  D          distinct exact signatures
  top_share  rows in the largest signature class / rows used (m)
  sing_share signatures carried by exactly one row / D

Sources: 40 panmictic calibration screens (results/sim933_screens), 8 gap and
12 island screens (results/sim933_gap_island), the validity sweep
(results/validity_sweep), and the 300 prior-drawn reference screens
(results/abc_reference, scripts/90). Screens with approximated p-values, no output, or
D = 0 are listed with a reason and left out of the table.

    python3 scripts/91_abc_reference_table.py --out results/tables/abc_reference.csv
"""

import argparse
import csv
import glob
import json
import os
import re
from collections import Counter

BP = re.compile(r"^\d+-\d+$")


def summaries(path):
    c = Counter()
    for r in csv.DictReader(open(path)):
        cell = r["breakpoints"].split(",")[0].strip()
        parts = [p.strip() for p in cell.split("&")]
        if len(parts) != 2 or not all(BP.match(p) for p in parts):
            continue
        c[cell] += 1
    m = sum(c.values())
    D = len(c)
    if D == 0:
        return {"D": 0, "m": m, "top_share": float("nan"), "sing_share": float("nan")}
    return {"D": D, "m": m, "top_share": max(c.values()) / m,
            "sing_share": sum(1 for v in c.values() if v == 1) / D}


def approx_p(log):
    if not os.path.exists(log):
        return None
    t = open(log).read()
    if "Log saved" not in t:
        return None
    mm = re.search(r"p-values approximated \(HS\) :\s+([0-9.e+]+)", t)
    return float(mm.group(1)) if mm else -1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--real", default="results/recombination_full/msv933_3seq_triplets.csv")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    truth = {}
    for f, label in [("results/tables/recomb_sim933_truth.csv", None),
                     ("results/tables/recomb_sim933_gap_truth.csv", "gap"),
                     ("results/tables/recomb_sim933_island_truth.csv", "island_m5e-4")]:
        for r in csv.DictReader(open(f)):
            tag = "s_d%s_n933_r%g_%s" % (r["demes"], float(r["rho_per_site"]), r["replicate"])
            truth[tag] = (float(r["true_topology_changes"]),
                          label or "panmictic", float(r["rho_per_site"]))
    for tp in glob.glob("results/abc_reference/fasta/abc_*.truth.json"):
        j = json.load(open(tp))
        tag = os.path.basename(tp)[:-len(".truth.json")]
        truth[tag] = (float(j["true_topology_changes"]), "abc_prior", j["rho"])
    for tp in glob.glob("results/validity_sweep/v_*.truth.json"):
        j = json.load(open(tp))
        tag = os.path.basename(tp)[:-len(".truth.json")]
        truth[tag] = (float(j["true_topology_changes"]), j["scenario"], j["rho_per_site"])

    rec_files = (glob.glob("results/sim933_screens/**/*.3s.rec.csv", recursive=True)
                 + glob.glob("results/sim933_gap_island/s_*/*.3s.rec.csv")
                 + glob.glob("results/validity_sweep/v_*/*.3s.rec.csv")
                 + glob.glob("results/abc_reference/abc_*/*.3s.rec.csv"))
    rows, dropped = [], Counter()
    seen = set()
    for f in sorted(rec_files):
        tag = os.path.basename(f)[:-len(".3s.rec.csv")]
        if tag not in truth or tag in seen:
            continue
        seen.add(tag)
        ap_ = approx_p(f.replace(".rec.csv", ".log"))
        if ap_ is None:
            dropped["no complete log"] += 1
            continue
        if ap_ != 0:
            dropped["approximated p-values"] += 1
            continue
        s = summaries(f)
        if s["D"] == 0:
            dropped["D = 0"] += 1
            continue
        K, scen, rho = truth[tag]
        rows.append({"tag": tag, "scenario": scen, "rho": rho, "K": K, **s})
    nores = [t for t in truth if t not in seen]
    dropped["no 3SEQ rec.csv (no recombinant flagged, or not returned)"] += len(nores)

    real = summaries(a.real)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["tag", "scenario", "rho", "K", "D", "m",
                                           "top_share", "sing_share"])
        w.writeheader()
        w.writerows(rows)
    with open(a.out.replace(".csv", "_real.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["D", "m", "top_share", "sing_share"])
        w.writeheader()
        w.writerow(real)
    print("reference rows: %d" % len(rows))
    print("by scenario:", dict(Counter(r["scenario"] for r in rows)))
    print("dropped:", dict(dropped))
    print("real screen:", real)


if __name__ == "__main__":
    main()
