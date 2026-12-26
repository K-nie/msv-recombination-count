#!/usr/bin/env python3
"""
Rarefaction of the saved 3SEQ output: how fast do distinct recombination
events accumulate as recipient sequences are added, with detection held fixed?

    python3 scripts/20_event_rarefaction.py \
        results/recombination_full/msv933_3seq_triplets.csv \
        --out results/tables/recomb_rarefaction_fixed.csv

This answers a narrower question than `scripts/21_subsample_screen.py`, and
the difference matters enough to state it in the output file name.

The input is one best-supported triplet per child from the 933-genome run.
Drawing a random subset of those rows is NOT the same as running 3SEQ on a
random subset of the alignment: which triplet wins for a given child depends
on which sequences were available as parents, and notes/16 documents that
parent attribution changes when the candidate set changes. So this script
measures accumulation of distinct events over recipients at FIXED detection,
which is a classical rarefaction of an already-observed multiset. The curve
that supports a claim about sampling effort needs re-detection, which is what
script 21 does by rerunning 3SEQ.

Both curves are reported in notes/18 because they bracket the question: this
one holds attribution constant, the other lets it move.

The collapsing criteria are imported from scripts/17_recomb_events.py rather
than reimplemented, so the counts here are the same function of the same rows
that produced the numbers in notes/16.
"""

import argparse
import csv
import importlib.util
import random
import statistics
import sys
from pathlib import Path


def load_events_module():
    """Import scripts/17_recomb_events.py, whose name is not a valid identifier."""
    path = Path(__file__).with_name("17_recomb_events.py")
    spec = importlib.util.spec_from_file_location("recomb_events", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


EV = load_events_module()


def criteria_counts(rows, tolerance):
    """
    Distinct event counts under the three criteria of notes/16, for a list of
    (row, breakpoint-midpoint-pair) tuples.
    """
    strain_pair, strain_pair_bp, sig_exact = set(), set(), set()
    for r, bp in rows:
        pair = tuple(sorted((EV.strain_of(r["P_ACCNUM"]),
                             EV.strain_of(r["Q_ACCNUM"]))))
        strain_pair.add(pair)
        strain_pair_bp.add((pair, tuple(int(x // tolerance) for x in bp)))
        sig_exact.add((pair, r["breakpoints"].split(",")[0].strip()))
    return {"strain_pair": len(strain_pair),
            "strain_pair_bp": len(strain_pair_bp),
            "signature_exact": len(sig_exact)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rec_csv")
    ap.add_argument("--out", default="results/tables/recomb_rarefaction_fixed.csv")
    ap.add_argument("--sizes", default="25,50,96,100,150,200,300,400,500,600,700,800,933")
    ap.add_argument("--replicates", type=int, default=200,
                    help="draws per size; cheap here, so the default is generous")
    ap.add_argument("--tolerance", type=int, default=50)
    ap.add_argument("--seed", type=int, default=20261205)
    ap.add_argument("--incidence-out",
                    default="results/tables/recomb_event_incidence.csv",
                    help="long table of recipient x event membership, one row "
                         "per recipient per criterion. This is what the "
                         "nonparametric richness estimators in "
                         "scripts/25_chao2_asymptote.R consume, so the event "
                         "keys they work on are defined here, by the same "
                         "functions that produce the counts, and never "
                         "reimplemented in R")
    args = ap.parse_args()

    rows = []
    with open(args.rec_csv) as fh:
        for r in csv.DictReader(fh):
            bp = EV.parse_breakpoints(r["breakpoints"])
            if bp is not None:
                rows.append((r, bp))
    if not rows:
        sys.exit("no parsable rows read")
    print(f"triplets usable: {len(rows)}")

    sizes = [int(s) for s in args.sizes.split(",") if int(s) <= len(rows)]
    if len(rows) not in sizes:
        sizes.append(len(rows))

    rng = random.Random(args.seed)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)

    per_rep = []
    summary = []
    for n in sizes:
        reps = 1 if n == len(rows) else args.replicates
        vals = {"strain_pair": [], "strain_pair_bp": [], "signature_exact": []}
        for rep in range(reps):
            draw = rows if n == len(rows) else rng.sample(rows, n)
            counts = criteria_counts(draw, args.tolerance)
            for k, v in counts.items():
                vals[k].append(v)
                per_rep.append({"n_children": n, "replicate": rep,
                                "criterion": k, "n_events": v})
        for k, v in vals.items():
            v_sorted = sorted(v)
            summary.append({
                "criterion": k, "n_children": n, "replicates": reps,
                "mean": round(statistics.fmean(v), 3),
                "sd": round(statistics.stdev(v), 3) if len(v) > 1 else 0.0,
                "min": v_sorted[0], "max": v_sorted[-1],
                "q025": v_sorted[int(0.025 * (len(v) - 1))],
                "q975": v_sorted[int(0.975 * (len(v) - 1))],
            })

    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)
    if args.incidence_out:
        inc = Path(args.incidence_out)
        inc.parent.mkdir(parents=True, exist_ok=True)
        with open(inc, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["recipient", "criterion", "event_key"])
            for r, bp in rows:
                pair = tuple(sorted((EV.strain_of(r["P_ACCNUM"]),
                                     EV.strain_of(r["Q_ACCNUM"]))))
                binned = tuple(int(x // args.tolerance) for x in bp)
                keys = {
                    "strain_pair": "|".join(pair),
                    "strain_pair_bp": "|".join(pair) + "@" +
                                      ",".join(str(b * args.tolerance)
                                               for b in binned),
                    "signature_exact": "|".join(pair) + "@" +
                                       r["breakpoints"].split(",")[0].strip(),
                }
                for crit, key in keys.items():
                    w.writerow([r["C_ACCNUM"], crit, key])
        print(f"wrote {inc}")

    rep_path = out.with_name(out.stem + "_replicates.csv")
    with open(rep_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["n_children", "replicate",
                                           "criterion", "n_events"])
        w.writeheader()
        w.writerows(per_rep)

    print()
    hdr = f"{'n':>5} " + "".join(f"{c:>26}" for c in
                                 ("strain_pair", "strain_pair_bp", "signature_exact"))
    print(hdr)
    for n in sizes:
        cells = []
        for c in ("strain_pair", "strain_pair_bp", "signature_exact"):
            s = next(r for r in summary if r["n_children"] == n and r["criterion"] == c)
            cells.append(f"{s['mean']:>10.2f} +/- {s['sd']:<5.2f} [{s['q025']}-{s['q975']}]")
        print(f"{n:>5} " + "".join(f"{c:>26}" for c in cells))
    print()
    print(f"wrote {out} and {rep_path}")


if __name__ == "__main__":
    main()
