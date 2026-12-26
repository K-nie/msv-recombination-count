#!/usr/bin/env python3
"""Is the capsid-side / replication-side module pairing non-random, and how
many combinations would free exchange produce?

Three questions, one script.

1. The occupancy question. 933 genomes fall into 14 capsid-side and 18
   replication-side modules, so 252 combinations are possible and 27 occur.
   A count on its own says nothing: the two margins are extremely uneven
   (the largest capsid module holds 734 of 933 genomes, the largest
   replication module 760), and uneven margins alone depress the number of
   occupied cells. The null therefore holds both margins fixed exactly, by
   permuting the replication-module label over genomes. Every permutation
   keeps all 14 capsid module sizes and all 18 replication module sizes, so
   what is being tested is the pairing and nothing else.

   That null still treats 933 genomes as 933 independent draws, which they
   are not: most of them sit in near-clonal clades, so it is the upper bound
   on significance rather than the honest test. Two corrections are applied
   here, and a third (simulating each module label as a character evolving
   down the dated tree) lives in scripts/module_null_tree.R:
     - rarefaction: one genome per near-identical group, re-permuted;
   A third correction was tried and discarded: permuting a table with one row
   per occupied combination rather than one per genome. That table's margins
   already encode how many partners each module has, so permuting it cannot
   change the number of occupied cells and the test is vacuous (p = 1 by
   construction).

2. The association question. "The halves can mix but mostly do not" is a
   statement about agreement between two partitions of the same 933 genomes,
   so it is measured with the standard partition-agreement indices, adjusted
   Rand and adjusted mutual information (both corrected for chance, both 0
   under independence and 1 for identical partitions), plus Cramer's V on the
   contingency table. Permutation gives the p-value; the asymptotic chi-square
   does not apply to a 14 x 18 table this sparse.

3. The robustness question. The module count, and therefore the combination
   count, is a function of the identity threshold: any cut that makes more
   groups makes more cells. The grid below reports the counts at 90-98%
   identity under three linkage rules so the reader can see what tracks the
   threshold and what does not.

Clustering here is scipy's hierarchical clustering cut at a distance of
1 - threshold, not the greedy single-pass used by scripts/module_cluster.py.
Both satisfy the same criterion under complete linkage (every pair in a group
at or above the threshold), but the greedy pass depends on the order genomes
are presented in and spans 12-14 capsid groups over random orders, while the
hierarchical cut is deterministic. The greedy input-order clustering is still
reported as a row of the grid so the numbers in notes/15 can be located.

Usage:
    python3 scripts/module_association.py [--perms 10000] [--seed 1]

Writes results/tables/module_association.csv  (one row per clustering setting)
       results/tables/module_null_combinations.csv  (null distributions, baseline)
       results/tables/module_clusters_deterministic.csv  (baseline partition,
           read by scripts/module_null_tree.R)
"""
import argparse
import collections
import csv
import re
import sys

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.stats import chi2_contingency
from sklearn.metrics import adjusted_mutual_info_score, adjusted_rand_score

sys.path.insert(0, "scripts")
from extract_genes import read_fasta

ALN = "data/processed/msv_935.aln.fasta"
PARTS = {"cap": (173, 1229), "rep": (1403, 2584)}
BASE_THRESH = 0.94
BASE_METHOD = "complete"
GRID_THRESH = [0.90, 0.92, 0.94, 0.96, 0.98]
GRID_METHOD = ["complete", "average", "single"]
CLONAL_THRESH = 0.99   # whole-genome identity defining a near-identical group


# ---------------------------------------------------------------- sequence I/O

def encode(seqs):
    arr = np.frombuffer("".join(seqs).upper().encode(), dtype=np.uint8)
    return arr.reshape(len(seqs), -1)


def identity_matrix(M):
    """Pairwise identity counted over columns where neither sequence has a gap
    or an N, the criterion used for the strain assignment (Muhire et al. 2013).
    """
    ok = ~((M == ord("-")) | (M == ord("N")))
    n = M.shape[0]
    I = np.zeros((n, n))
    for i in range(n):
        shared = ok[i] & ok
        denom = shared.sum(1)
        I[i] = np.where(denom > 0, ((M[i] == M) & shared).sum(1) / np.maximum(denom, 1), 0.0)
    return I


def strain_label(name):
    """Strain token from the sequence name; see scripts/module_cluster.py for
    why this is a regex and not a split on "_"."""
    m = re.search(r"_(MSV[A-Z]|unassigned)_", name)
    if not m:
        return "?"
    s = m.group(1)
    return "SIS" if s == "unassigned" else s.replace("MSV", "")


# ---------------------------------------------------------------- clustering

def cluster_hierarchical(I, thresh, method):
    """Hierarchical clustering of 1 - identity, cut at 1 - thresh.

    Under complete linkage the cut guarantees every pair within a group is at
    or above thresh identity, which is the strain-assignment criterion; under
    average and single linkage the cut is on the respective linkage distance,
    which is why those rows of the grid are labelled by their method.
    """
    D = 1.0 - I
    np.fill_diagonal(D, 0.0)
    D = (D + D.T) / 2.0           # kill float asymmetry; identity is symmetric
    Z = linkage(squareform(D, checks=False), method=method)
    return fcluster(Z, t=1.0 - thresh, criterion="distance")


def cluster_greedy(I, thresh, order=None):
    """The order-dependent single pass used by scripts/module_cluster.py."""
    n = I.shape[0]
    order = list(range(n)) if order is None else order
    groups = []
    for i in order:
        for g in groups:
            if all(I[i, j] >= thresh for j in g):
                g.append(i)
                break
        else:
            groups.append([i])
    out = np.zeros(n, dtype=int)
    for gi, g in enumerate(sorted(groups, key=len, reverse=True), start=1):
        for i in g:
            out[i] = gi
    return out


def relabel_by_size(labels):
    """Renumber so group 1 is the largest, as the existing tables are."""
    sizes = collections.Counter(labels)
    order = {old: new for new, (old, _) in
             enumerate(sorted(sizes.items(), key=lambda kv: (-kv[1], kv[0])), start=1)}
    return np.array([order[x] for x in labels])


# ---------------------------------------------------------------- statistics

def occupied(cap, rep):
    """Number of distinct (capsid module, replication module) combinations."""
    return len(np.unique(cap.astype(np.int64) * 10000 + rep.astype(np.int64)))


def cramers_v(cap, rep):
    tab = contingency(cap, rep)
    chi2 = chi2_contingency(tab, correction=False)[0]
    n = tab.sum()
    k = min(tab.shape) - 1
    return float(np.sqrt(chi2 / (n * k))) if k > 0 else float("nan")


def contingency(cap, rep):
    caps = np.unique(cap)
    reps = np.unique(rep)
    ci = {c: i for i, c in enumerate(caps)}
    ri = {r: i for i, r in enumerate(reps)}
    tab = np.zeros((len(caps), len(reps)), dtype=int)
    for a, b in zip(cap, rep):
        tab[ci[a], ri[b]] += 1
    return tab


def describe(cap, rep):
    tab = contingency(cap, rep)
    return {
        "n_genomes": int(len(cap)),
        "n_cap": int(tab.shape[0]),
        "n_rep": int(tab.shape[1]),
        "possible": int(tab.shape[0] * tab.shape[1]),
        "observed": int((tab > 0).sum()),
        "largest_cap_share": float(tab.sum(1).max() / tab.sum()),
        "largest_rep_share": float(tab.sum(0).max() / tab.sum()),
        "largest_cell_share": float(tab.max() / tab.sum()),
        "ari": float(adjusted_rand_score(cap, rep)),
        "ami": float(adjusted_mutual_info_score(cap, rep)),
        "cramers_v": cramers_v(cap, rep),
    }


def permute_null(cap, rep, perms, rng):
    """Permutation null with both margins fixed exactly.

    A permutation of the replication-module label over genomes leaves every
    capsid module size and every replication module size untouched, so the
    only thing destroyed is which capsid module each replication module is
    found with. Returns the null draws for the three statistics.
    """
    cap64 = cap.astype(np.int64) * 10000
    out = {"observed": np.empty(perms, dtype=int),
           "ari": np.empty(perms),
           "cramers_v": np.empty(perms)}
    work = rep.copy()
    for b in range(perms):
        rng.shuffle(work)
        out["observed"][b] = len(np.unique(cap64 + work.astype(np.int64)))
        out["ari"][b] = adjusted_rand_score(cap, work)
        out["cramers_v"][b] = cramers_v(cap, work)
    return out


def p_low(obs, null):
    """One-sided p for a statistic expected to be SMALLER than the null."""
    return (1 + int(np.sum(null <= obs))) / (len(null) + 1)


def p_high(obs, null):
    return (1 + int(np.sum(null >= obs))) / (len(null) + 1)


def summarise_null(name, obs, null, direction):
    q = np.percentile(null, [2.5, 50, 97.5])
    return {
        "statistic": name,
        "observed": obs,
        "null_min": float(np.min(null)),
        "null_2.5pct": float(q[0]),
        "null_median": float(q[1]),
        "null_97.5pct": float(q[2]),
        "null_max": float(np.max(null)),
        "permutations": len(null),
        "p_one_sided": p_low(obs, null) if direction == "low" else p_high(obs, null),
        "direction_tested": direction,
    }


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--perms", type=int, default=10000,
                    help="permutations for the baseline null")
    ap.add_argument("--grid-perms", type=int, default=2000,
                    help="permutations per clustering setting in the grid")
    ap.add_argument("--rarefy", type=int, default=200,
                    help="rarefaction replicates (one genome per near-identical group)")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    recs = read_fasta(ALN)
    names = [n for n, _ in recs]
    labels = [strain_label(n) for n in names]
    print(f"{len(recs)} genomes; strain labels: "
          f"{dict(sorted(collections.Counter(labels).items()))}")
    if "?" in labels:
        raise SystemExit("a sequence name carries no strain token; check the alignment")

    half = {}
    for part, (a, b) in PARTS.items():
        half[part] = identity_matrix(encode([s[a - 1:b] for _, s in recs]))
        print(f"{part}: identity matrix done "
              f"(median off-diagonal {np.median(half[part][~np.eye(len(recs), dtype=bool)]):.3f})")
    I_full = identity_matrix(encode([s for _, s in recs]))

    # ---- baseline partition, deterministic complete linkage at 94%
    cap = relabel_by_size(cluster_hierarchical(half["cap"], BASE_THRESH, BASE_METHOD))
    rep = relabel_by_size(cluster_hierarchical(half["rep"], BASE_THRESH, BASE_METHOD))
    base = describe(cap, rep)
    print("\nbaseline (deterministic complete linkage, 94% identity)")
    for k, v in base.items():
        print(f"  {k:>18}: {v}")

    with open("results/tables/module_clusters_deterministic.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["genome", "strain_label", "cap_group", "rep_group"])
        for i, nm in enumerate(names):
            w.writerow([nm, labels[i], cap[i], rep[i]])

    # ---- null 1: genome-level permutation, margins fixed
    print(f"\npermuting replication modules over genomes, {args.perms} draws "
          "(margins fixed; genomes treated as independent)")
    null = permute_null(cap, rep, args.perms, rng)
    rows = [summarise_null("distinct_combinations_genome_perm", base["observed"],
                           null["observed"], "low"),
            summarise_null("ari_genome_perm", base["ari"], null["ari"], "high"),
            summarise_null("cramers_v_genome_perm", base["cramers_v"],
                           null["cramers_v"], "high")]
    for r in rows:
        print(f"  {r['statistic']:>34}: observed {r['observed']:.4g}  "
              f"null median {r['null_median']:.4g} "
              f"[{r['null_2.5pct']:.4g}, {r['null_97.5pct']:.4g}]  p = {r['p_one_sided']:.2g}")

    # ---- null 2: rarefaction to one genome per near-identical group
    clonal = relabel_by_size(cluster_hierarchical(I_full, CLONAL_THRESH, "complete"))
    groups = collections.defaultdict(list)
    for i, g in enumerate(clonal):
        groups[g].append(i)
    print(f"\nrarefaction: {len(groups)} near-identical groups at "
          f"{CLONAL_THRESH:.0%} whole-genome identity "
          f"(largest {max(len(v) for v in groups.values())} genomes)")
    rar_obs, rar_med, rar_p, rar_ari, rar_ari_p, rar_ari_null = [], [], [], [], [], []
    for _ in range(args.rarefy):
        idx = np.array([rng.choice(v) for v in groups.values()])
        c, r = relabel_by_size(cap[idx]), relabel_by_size(rep[idx])
        d = describe(c, r)
        n = permute_null(c, r, 200, rng)
        rar_obs.append(d["observed"])
        rar_med.append(float(np.median(n["observed"])))
        rar_p.append(p_low(d["observed"], n["observed"]))
        rar_ari.append(d["ari"])
        rar_ari_p.append(p_high(d["ari"], n["ari"]))
        rar_ari_null.append(float(np.median(n["ari"])))
    print(f"  observed combinations  median {np.median(rar_obs):.1f} "
          f"[{np.min(rar_obs)}, {np.max(rar_obs)}]")
    print(f"  null median            median {np.median(rar_med):.1f}")
    print(f"  p (combinations)       median {np.median(rar_p):.3g}  "
          f"max {np.max(rar_p):.3g}")
    print(f"  ARI                    median {np.median(rar_ari):.3f}  "
          f"p median {np.median(rar_ari_p):.3g}")
    blank = {k: "" for k in ("null_min", "null_2.5pct", "null_97.5pct", "null_max")}
    rows.append({"statistic": "distinct_combinations_rarefied", **blank,
                 "observed": float(np.median(rar_obs)),
                 "null_median": float(np.median(rar_med)),
                 "permutations": 200 * args.rarefy,
                 "p_one_sided": float(np.median(rar_p)),
                 "direction_tested": "low",
                 "note": f"medians over {args.rarefy} rarefied sets of "
                         f"{len(groups)} genomes, one per near-identical group at "
                         f"{CLONAL_THRESH:.0%} whole-genome identity; observed "
                         f"ranged {np.min(rar_obs)}-{np.max(rar_obs)}, "
                         f"largest p {np.max(rar_p):.3g}"})
    rows.append({"statistic": "ari_rarefied", **blank,
                 "observed": float(np.median(rar_ari)),
                 "null_median": float(np.median(rar_ari_null)),
                 "permutations": 200 * args.rarefy,
                 "p_one_sided": float(np.median(rar_ari_p)),
                 "direction_tested": "high",
                 "note": f"medians over {args.rarefy} rarefied sets; ARI ranged "
                         f"{np.min(rar_ari):.3f}-{np.max(rar_ari):.3f}, "
                         f"largest p {np.max(rar_ari_p):.3g}"})

    for r in rows:
        r.setdefault("note", "")
    with open("results/tables/module_null_combinations.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow(r)

    # ---- the grid
    print("\nthreshold and linkage grid")
    grid = []
    for method in GRID_METHOD:
        for t in GRID_THRESH:
            c = relabel_by_size(cluster_hierarchical(half["cap"], t, method))
            r = relabel_by_size(cluster_hierarchical(half["rep"], t, method))
            d = describe(c, r)
            n = permute_null(c, r, args.grid_perms, rng)
            d.update({
                "threshold": t, "linkage": method,
                "null_median_observed": float(np.median(n["observed"])),
                "obs_over_null": d["observed"] / float(np.median(n["observed"])),
                "p_combinations": p_low(d["observed"], n["observed"]),
                "null_median_ari": float(np.median(n["ari"])),
                "p_ari": p_high(d["ari"], n["ari"]),
                "permutations": args.grid_perms,
            })
            grid.append(d)
            print(f"  {method:>8} {t:.2f}: cap {d['n_cap']:>3} rep {d['n_rep']:>3} "
                  f"possible {d['possible']:>5} observed {d['observed']:>4} "
                  f"null {d['null_median_observed']:>6.1f} "
                  f"ratio {d['obs_over_null']:.3f} p {d['p_combinations']:.2g} "
                  f"ARI {d['ari']:.3f} (null {d['null_median_ari']:+.3f}) "
                  f"AMI {d['ami']:.3f} V {d['cramers_v']:.3f}")

    # the greedy input-order pass, for comparison with notes/15
    gc = cluster_greedy(half["cap"], BASE_THRESH)
    gr = cluster_greedy(half["rep"], BASE_THRESH)
    d = describe(gc, gr)
    n = permute_null(gc, gr, args.grid_perms, rng)
    d.update({"threshold": BASE_THRESH, "linkage": "greedy_input_order",
              "null_median_observed": float(np.median(n["observed"])),
              "obs_over_null": d["observed"] / float(np.median(n["observed"])),
              "p_combinations": p_low(d["observed"], n["observed"]),
              "null_median_ari": float(np.median(n["ari"])),
              "p_ari": p_high(d["ari"], n["ari"]),
              "permutations": args.grid_perms})
    grid.append(d)
    print(f"  {'greedy':>8} {BASE_THRESH:.2f}: cap {d['n_cap']:>3} rep {d['n_rep']:>3} "
          f"possible {d['possible']:>5} observed {d['observed']:>4} "
          f"null {d['null_median_observed']:>6.1f} "
          f"ratio {d['obs_over_null']:.3f} p {d['p_combinations']:.2g} "
          f"ARI {d['ari']:.3f} (null {d['null_median_ari']:+.3f}) "
          f"AMI {d['ami']:.3f} V {d['cramers_v']:.3f}")

    cols = ["linkage", "threshold", "n_genomes", "n_cap", "n_rep", "possible",
            "observed", "null_median_observed", "obs_over_null", "p_combinations",
            "ari", "null_median_ari", "p_ari", "ami", "cramers_v",
            "largest_cap_share", "largest_rep_share", "largest_cell_share",
            "permutations"]
    with open("results/tables/module_association.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for d in grid:
            w.writerow({k: d[k] for k in cols})
    print("\nwrote results/tables/module_association.csv, "
          "module_null_combinations.csv, module_clusters_deterministic.csv")


if __name__ == "__main__":
    main()
