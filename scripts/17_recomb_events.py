#!/usr/bin/env python3
"""
Collapse the full-scale 3SEQ screen into a count of distinct recombination
events, and turn that count into an exchange rate per lineage-year.

    python3 scripts/17_recomb_events.py <3seq_rec_csv> [--out-prefix results/tables/recomb_full]

Input is the merged `3s.rec.csv` from the 933-genome run: one row per
recombinant child, carrying its best-supported triplet (two parents P and Q)
and the two breakpoint confidence intervals.

3SEQ reports triplets, not events. Every child that is significant gets its
own row, so 933 rows is 933 triplets, not 933 independent exchanges: a single
ancestral event inherited by a whole clade appears once per descendant. The
numerator of lambda_rec is the number of distinct events, which means
collapsing triplets that describe the same exchange.

There is no single correct collapsing rule, so this script reports the count
under several, from coarsest to finest, and leaves the choice explicit:

  strain_pair        distinct unordered pairs of parental strain labels
  strain_pair_bp     the above, further split by breakpoint signature binned
                     to a tolerance (default 50 nt)
  signature_exact    distinct (parent strain pair, exact breakpoint interval)

The strain label is read by matching the MSV[A-Z] / unassigned token anywhere
in the FASTA header, never by splitting on '_' and taking a fixed field.
RefSeq headers carry an extra field (NC_075135_MSVA_c13_NA), so a fixed index
silently returns the accession's second half as the strain -- the error
recorded in notes/15 for module_cluster.py.
"""

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

STRAIN_RE = re.compile(r"^(MSV[A-Z]|unassigned)$")


def strain_of(header):
    """Strain label from a FASTA header, by token match rather than position."""
    for field in header.split("_"):
        if STRAIN_RE.match(field):
            return field
    return "unknown"


def parse_breakpoints(cell):
    """
    Return the midpoints of the two breakpoint confidence intervals.

    3SEQ writes them as "1169-1216 & 2016-2016". A row may carry a second
    comma-separated alternative signature; only the first is used, which is
    the one 3SEQ ranks best.
    """
    cell = cell.split(",")[0].strip()
    mids = []
    for part in cell.split("&"):
        part = part.strip()
        m = re.match(r"^(\d+)-(\d+)$", part)
        if not m:
            return None
        lo, hi = int(m.group(1)), int(m.group(2))
        mids.append((lo + hi) / 2.0)
    return tuple(mids) if len(mids) == 2 else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rec_csv")
    ap.add_argument("--out-prefix", default="results/tables/recomb_full")
    ap.add_argument("--tolerance", type=int, default=50,
                    help="breakpoint bin width in nt for strain_pair_bp")
    ap.add_argument("--lineage-years", type=float, default=20409.8,
                    help="denominator L; sampling-window lineage-years")
    ap.add_argument("--min-rec-length", type=int, default=0,
                    help="drop triplets whose min_rec_length is below this")
    args = ap.parse_args()

    rows = []
    with open(args.rec_csv) as fh:
        for r in csv.DictReader(fh):
            rows.append(r)
    if not rows:
        sys.exit("no rows read")

    bp_field = "breakpoints"
    kept, dropped_bp, dropped_len = [], 0, 0
    for r in rows:
        if int(r["min_rec_length"]) < args.min_rec_length:
            dropped_len += 1
            continue
        bp = parse_breakpoints(r[bp_field])
        if bp is None:
            dropped_bp += 1
            continue
        kept.append((r, bp))

    print(f"triplets read                 : {len(rows)}")
    if args.min_rec_length:
        print(f"dropped, min_rec_length < {args.min_rec_length:<4}: {dropped_len}")
    print(f"dropped, unparsable breakpoints: {dropped_bp}")
    print(f"triplets used                 : {len(kept)}")

    strain_pair = set()
    strain_pair_bp = set()
    sig_exact = set()
    pair_counts = Counter()
    members = defaultdict(list)

    for r, bp in kept:
        p = strain_of(r["P_ACCNUM"])
        q = strain_of(r["Q_ACCNUM"])
        pair = tuple(sorted((p, q)))
        strain_pair.add(pair)
        pair_counts[pair] += 1

        binned = tuple(int(x // args.tolerance) for x in bp)
        key = (pair, binned)
        strain_pair_bp.add(key)
        members[key].append(r["C_ACCNUM"])

        sig_exact.add((pair, r[bp_field].split(",")[0].strip()))

    L = args.lineage_years
    print()
    print(f"{'criterion':<20} {'n events':>9} {'lambda_rec (per lineage-year)':>32}")
    for name, n in (("strain_pair", len(strain_pair)),
                    (f"strain_pair_bp ({args.tolerance}nt)", len(strain_pair_bp)),
                    ("signature_exact", len(sig_exact))):
        print(f"{name:<20} {n:>9} {n / L:>32.3e}")

    out = Path(args.out_prefix)
    out.parent.mkdir(parents=True, exist_ok=True)

    with open(f"{out}_events.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["parent_strain_1", "parent_strain_2",
                    f"bp1_bin_{args.tolerance}nt", f"bp2_bin_{args.tolerance}nt",
                    "n_recipient_triplets", "recipients"])
        for (pair, binned), recips in sorted(
                members.items(), key=lambda kv: -len(kv[1])):
            w.writerow([pair[0], pair[1],
                        binned[0] * args.tolerance, binned[1] * args.tolerance,
                        len(recips), ";".join(sorted(recips))])

    with open(f"{out}_strain_pairs.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["parent_strain_1", "parent_strain_2", "n_recipient_triplets"])
        for pair, c in pair_counts.most_common():
            w.writerow([pair[0], pair[1], c])

    with open(f"{out}_rate.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["criterion", "n_events", "lineage_years", "lambda_rec"])
        for name, n in (("strain_pair", len(strain_pair)),
                        (f"strain_pair_bp_{args.tolerance}nt", len(strain_pair_bp)),
                        ("signature_exact", len(sig_exact))):
            w.writerow([name, n, L, n / L])

    print()
    print(f"wrote {out}_events.csv, {out}_strain_pairs.csv, {out}_rate.csv")


if __name__ == "__main__":
    main()
