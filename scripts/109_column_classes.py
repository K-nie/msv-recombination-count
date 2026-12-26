#!/usr/bin/env python3
"""
One function for every column count in this project, so the real alignment and
the simulated sets are compared like for like.

A column is classified from its A/C/G/T states only. Gaps and any other
character are ignored, which is the convention the real alignment needs and
which simulated data never exercises (it holds only A, C, G and T).

  variable      two or more distinct A/C/G/T states
  singleton     variable, and the minor state is carried by exactly one sequence
  informative   variable, and the minor state is carried by two or more
                sequences (parsimony-informative)

variable = singleton + informative, by construction, which the script asserts.
Also reported: mean pairwise divergence over A/C/G/T positions, pairwise
deletion, so it is the same quantity the simulations target.

    python scripts/109_column_classes.py --fasta A.fasta B.fasta --label set_name
    python scripts/109_column_classes.py --glob 'dir/*.fasta' --label abc --out counts.csv
"""
import argparse, csv, glob as globmod, sys
import numpy as np

ACGT = [b"A", b"C", b"G", b"T"]


def read_alignment(path):
    seqs, cur = [], []
    for line in open(path):
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur)); cur = []
        else:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return np.frombuffer("".join(seqs).upper().encode(), dtype="S1").reshape(len(seqs), -1)


def classify(arr):
    """variable / singleton / informative column counts, A/C/G/T only."""
    var = sing = info = 0
    for j in range(arr.shape[1]):
        col = arr[:, j]
        counts = sorted((int((col == b).sum()) for b in ACGT), reverse=True)
        counts = [c for c in counts if c > 0]
        if len(counts) < 2:
            continue
        var += 1
        if counts[1] == 1:
            sing += 1
        else:
            info += 1
    assert var == sing + info
    return var, sing, info


def divergence(arr):
    """Mean pairwise p-distance over positions where both sequences have a base."""
    code = np.full(arr.shape, -1, dtype=np.int8)
    for i, b in enumerate(ACGT):
        code[arr == b] = i
    n = code.shape[0]
    tot, cnt = 0.0, 0
    step = max(1, n // 120)                      # subsample rows for large alignments
    rows = list(range(0, n, step))
    for a in range(len(rows)):
        xa = code[rows[a]]
        for b in range(a + 1, len(rows)):
            xb = code[rows[b]]
            ok = (xa >= 0) & (xb >= 0)
            if ok.any():
                tot += float((xa[ok] != xb[ok]).mean()); cnt += 1
    return tot / cnt if cnt else float("nan")


ap = argparse.ArgumentParser()
ap.add_argument("--fasta", nargs="*", default=[])
ap.add_argument("--glob", default=None)
ap.add_argument("--label", required=True)
ap.add_argument("--out", default=None)
ap.add_argument("--divergence", action="store_true", help="also compute mean pairwise divergence")
a = ap.parse_args()

paths = list(a.fasta) + (sorted(globmod.glob(a.glob)) if a.glob else [])
if not paths:
    sys.exit("no alignments matched")

rows = []
for p in paths:
    arr = read_alignment(p)
    var, sing, info = classify(arr)
    rec = {"set": a.label, "file": p.split("/")[-1], "sequences": arr.shape[0],
           "columns": arr.shape[1], "variable": var, "singleton": sing, "informative": info}
    if a.divergence:
        rec["mean_pairwise_divergence"] = round(divergence(arr), 5)
    rows.append(rec)
    print(f"{a.label:12s} {rec['file']:34s} var {var:5d}  sing {sing:5d}  info {info:5d}", flush=True)

if a.out:
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("wrote", a.out)

import statistics as st
for k in ("variable", "singleton", "informative"):
    v = [r[k] for r in rows]
    print(f"  {a.label} {k:12s} median {st.median(v):7.0f}  range {min(v)}-{max(v)}")
