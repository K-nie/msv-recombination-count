#!/usr/bin/env python3
"""Association between the two genome halves, without clustering them.

The module analysis has to cut the genomes into groups before it can count
combinations, and the cut is a choice: 94% identity, one linkage rule, and in
the greedy pass an input order (see scripts/module_association.py). Any claim
that rests only on the cluster labels inherits that choice. This script asks
the same question without clustering anything.

Three measurements.

1. Mantel test. Pairwise distance on the capsid-side half against pairwise
   distance on the replication-side half, over all 434,778 genome pairs,
   Pearson and Spearman, with the standard tip-label permutation. If the two
   halves travelled together as one genome, the two distance matrices agree;
   if they reassorted freely, they do not.

2. Partial Mantel controlling for patristic distance on the dated tree. Two
   halves of the same genome are correlated partly because the genomes share
   ancestry, which is not evidence of linkage between the halves. Removing
   the patristic distance leaves the correlation that the shared genealogy
   does not already explain. Caveat, stated here because it matters: the tree
   was estimated from the whole alignment, both halves included, so the
   control contains some of the signal being tested and the partial
   correlation is a lower bound rather than an unbiased estimate.

3. Nearest-neighbour strain concordance, per half. For each genome, the
   strain label of its closest relative on the capsid side and on the
   replication side. A genome whose two halves point at different strains is
   the clustering-free version of "this genome's halves have different
   histories", and the count does not depend on any threshold. The number of
   cross-strain pairs that sit within the 94% strain criterion on one half is
   reported with it, for every strain label present.

Usage:
    python3 scripts/module_mantel.py [--perms 9999] [--seed 1]
      --patristic PATH   gzipped tab-separated patristic distance matrix,
                         written by ape::cophenetic on results/msv_timetree.nex
                         (see the README for the one-line R call)

Writes results/tables/module_mantel.csv
       results/tables/module_nearest_neighbour.csv
"""
import argparse
import collections
import csv
import gzip
import re
import sys

import numpy as np
from scipy.stats import rankdata

sys.path.insert(0, "scripts")
from extract_genes import read_fasta

ALN = "data/processed/msv_935.aln.fasta"
PARTS = {"cap": (173, 1229), "rep": (1403, 2584)}
THRESH = 0.94


def encode(seqs):
    arr = np.frombuffer("".join(seqs).upper().encode(), dtype=np.uint8)
    return arr.reshape(len(seqs), -1)


def identity_matrix(M):
    ok = ~((M == ord("-")) | (M == ord("N")))
    n = M.shape[0]
    I = np.zeros((n, n))
    for i in range(n):
        shared = ok[i] & ok
        denom = shared.sum(1)
        I[i] = np.where(denom > 0, ((M[i] == M) & shared).sum(1) / np.maximum(denom, 1), 0.0)
    return I


def strain_label(name):
    m = re.search(r"_(MSV[A-Z]|unassigned)_", name)
    if not m:
        return "?"
    s = m.group(1)
    return "SIS" if s == "unassigned" else s.replace("MSV", "")


def upper(M):
    iu = np.triu_indices_from(M, k=1)
    return M[iu]


def pearson(x, y):
    xc = x - x.mean()
    yc = y - y.mean()
    return float(xc @ yc / np.sqrt((xc @ xc) * (yc @ yc)))


def rank_matrix(M):
    """Rank-transform the off-diagonal entries, keeping the matrix form.

    A tip permutation reorders the off-diagonal entries of a symmetric matrix
    without changing the multiset of values, so the ranks can be taken once
    and then permuted: Spearman's Mantel is Pearson's on these matrices.
    """
    R = np.zeros_like(M)
    iu = np.triu_indices_from(M, k=1)
    r = rankdata(M[iu])
    R[iu] = r
    R[(iu[1], iu[0])] = r
    return R


def mantel(A, B, perms, rng):
    """Mantel test: correlation of two distance matrices, tip-label permutation."""
    iu = np.triu_indices_from(A, k=1)
    b = B[iu]
    obs = pearson(A[iu], b)
    n = A.shape[0]
    null = np.empty(perms)
    for i in range(perms):
        p = rng.permutation(n)
        null[i] = pearson(A[np.ix_(p, p)][iu], b)
    return obs, null


def partial_mantel(A, B, C, perms, rng):
    """Mantel correlation of A and B holding C fixed.

    r_AB|C from the three pairwise correlations (Smouse, Long & Sokal 1986);
    significance by permuting the tips of A, which keeps C's structure in
    place for every draw.
    """
    a, b, c = upper(A), upper(B), upper(C)

    def partial(av, bv, cv):
        rab, rac, rbc = pearson(av, bv), pearson(av, cv), pearson(bv, cv)
        return (rab - rac * rbc) / np.sqrt((1 - rac ** 2) * (1 - rbc ** 2))

    obs = partial(a, b, c)
    n = A.shape[0]
    iu = np.triu_indices(n, k=1)
    null = np.empty(perms)
    for i in range(perms):
        p = rng.permutation(n)
        null[i] = partial(A[np.ix_(p, p)][iu], b, c)
    return obs, null


def p_high(obs, null):
    return (1 + int(np.sum(np.abs(null) >= abs(obs)))) / (len(null) + 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--perms", type=int, default=9999)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--patristic", default=None,
                    help="gzipped TSV patristic matrix from the dated tree")
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    recs = read_fasta(ALN)
    names = [n for n, _ in recs]
    labels = np.array([strain_label(n) for n in names])
    D = {}
    for part, (a, b) in PARTS.items():
        I = identity_matrix(encode([s[a - 1:b] for _, s in recs]))
        np.fill_diagonal(I, 1.0)
        D[part] = 1.0 - (I + I.T) / 2.0
    n = len(names)
    print(f"{n} genomes, {n * (n - 1) // 2} pairs; "
          f"strain labels {dict(sorted(collections.Counter(labels).items()))}")

    rows = []

    # ---- 1. Mantel, both halves
    for name, A, B in (("mantel_pearson", D["cap"], D["rep"]),
                       ("mantel_spearman", rank_matrix(D["cap"]),
                        rank_matrix(D["rep"]))):
        obs, null = mantel(A, B, args.perms, rng)
        rows.append({"statistic": name, "observed": obs,
                     "null_median": float(np.median(null)),
                     "null_97.5pct": float(np.percentile(null, 97.5)),
                     "p_two_sided": p_high(obs, null),
                     "permutations": args.perms, "note": ""})
        print(f"{name}: r = {obs:.4f}, null median {np.median(null):+.4f}, "
              f"p = {rows[-1]['p_two_sided']:.2g}")

    # ---- 2. partial Mantel on patristic distance
    if args.patristic:
        with gzip.open(args.patristic, "rt") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            tips, vals = [], []
            for line in fh:
                f = line.rstrip("\n").split("\t")
                tips.append(f[0])
                vals.append([float(x) for x in f[1:]])
        P = np.array(vals)
        if hdr[0] == "":
            hdr = hdr[1:]
        idx = {t: i for i, t in enumerate(tips)}
        if set(tips) != set(names):
            raise SystemExit("patristic matrix tips do not match the alignment")
        order = [idx[nm] for nm in names]
        P = P[np.ix_(order, order)]
        obs, null = partial_mantel(D["cap"], D["rep"], P, args.perms, rng)
        rows.append({"statistic": "partial_mantel_pearson_given_patristic",
                     "observed": obs, "null_median": float(np.median(null)),
                     "null_97.5pct": float(np.percentile(null, 97.5)),
                     "p_two_sided": p_high(obs, null),
                     "permutations": args.perms,
                     "note": "control estimated from the whole alignment, so a "
                             "lower bound on the half-to-half correlation"})
        print(f"partial Mantel (given patristic): r = {obs:.4f}, "
              f"null median {np.median(null):+.4f}, p = {rows[-1]['p_two_sided']:.2g}")
        # the two pairwise correlations with the control, for the record
        for part in PARTS:
            rows.append({"statistic": f"mantel_pearson_{part}_vs_patristic",
                         "observed": pearson(upper(D[part]), upper(P)),
                         "null_median": "", "null_97.5pct": "", "p_two_sided": "",
                         "permutations": 0, "note": "descriptive"})

    with open("results/tables/module_mantel.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow(r)

    # ---- 3. nearest neighbour by half, and cross-strain pairs within 94%
    nn = {}
    for part in PARTS:
        M = D[part].copy()
        np.fill_diagonal(M, np.inf)
        nn[part] = M.argmin(1)
    disagree = [(names[i], labels[i], labels[nn["cap"][i]], labels[nn["rep"][i]])
                for i in range(n)
                if labels[nn["cap"][i]] != labels[nn["rep"][i]]]
    print(f"\ngenomes whose nearest relative on the capsid side carries a "
          f"different strain label than on the replication side: {len(disagree)} of {n}")
    for g, own, c, r in disagree:
        print(f"   {g}  (labelled {own}): capsid nearest {c}, replication nearest {r}")

    out = []
    for part in PARTS:
        close = D[part] <= 1 - THRESH
        np.fill_diagonal(close, False)
        for a in sorted(set(labels)):
            for b in sorted(set(labels)):
                if a >= b:
                    continue
                m = close[np.ix_(labels == a, labels == b)]
                out.append({"half": part, "strain_a": a, "strain_b": b,
                            "n_a": int((labels == a).sum()),
                            "n_b": int((labels == b).sum()),
                            "pairs_within_94pct": int(m.sum()),
                            "pairs_possible": int(m.size),
                            "max_identity": float(
                                1 - D[part][np.ix_(labels == a, labels == b)].min())})
    with open("results/tables/module_nearest_neighbour.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[
            "half", "strain_a", "strain_b", "n_a", "n_b",
            "pairs_within_94pct", "pairs_possible", "max_identity"])
        w.writeheader()
        for r in out:
            w.writerow(r)

    print("\ncross-strain pairs within the 94% criterion, by half "
          "(every strain pair with at least one such pair)")
    for r in out:
        if r["pairs_within_94pct"]:
            print(f"   {r['half']}  {r['strain_a']}-{r['strain_b']}: "
                  f"{r['pairs_within_94pct']} of {r['pairs_possible']} pairs, "
                  f"max identity {r['max_identity']:.4f}")
    print("\nhighest cross-strain identity per half, over all strain pairs")
    for part in PARTS:
        best = max((r for r in out if r["half"] == part), key=lambda r: r["max_identity"])
        print(f"   {part}: {best['strain_a']}-{best['strain_b']} "
              f"{best['max_identity']:.4f}")
    print("\nwrote results/tables/module_mantel.csv, module_nearest_neighbour.csv")


if __name__ == "__main__":
    main()
