#!/usr/bin/env python
"""
How many of the recombination events in a sample's ancestry can any screen
report, and how much of the shortfall is the one-row-per-sequence output
convention rather than the sample itself?

The detection correction in this paper is fitted to 3SEQ in its default
configuration, which keeps one best-supported triplet per flagged sequence. A
referee can reasonably ask whether a method that reports several events per
sequence, such as a curated RDP consensus, would not simply recover more of
them. That question is answerable without running another tool, because the
simulated replicates carry a known ancestral recombination graph.

For each replicate this script rebuilds the ARG from its recorded seed and
computes four quantities on the same genealogy.

  K        the topology-changing recombinations in the sample's ancestry.
           Recomputed here and checked against the recorded value.
  ceiling  the most events any screen could report if every sequence may carry
           at most one reported event, and the assignment of sequences to
           events is chosen as favourably as possible. A maximum bipartite
           matching between sequences and the events that moved them.
  random   the events reported when each moved sequence reports one of its own
           events at random, averaged over draws. The occupancy expectation.
  detected what 3SEQ actually reported, read from the truth table.

Reading. If `ceiling` is close to K, then the information is present in the
sample and the shortfall belongs to the output convention, so a method that
reports every event per sequence has room to recover more. If `ceiling` is well
below K, the shortfall is a property of the sample and no method can close it.

An event's moved sequences are taken from the edge differences at the
breakpoint, which is tskit's own account of which lineages changed ancestry
there.

Usage:
  python scripts/82_reporting_ceiling.py \
      --truth results/tables/recomb_sim933_truth.csv \
      --out results/tables/reporting_ceiling_n933.csv \
      --draws 200
"""

import argparse
import csv
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np

import msprime
import tskit
import scipy
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching


def build_arg(row):
    """Rebuild the exact simplified ARG for one recorded replicate."""
    n = int(row["n"])
    seed = int(row["seed"])
    rho = float(row["rho_per_site"])
    Ne = float(row["Ne"])
    seq_len = 2778
    demes = int(row.get("demes") or 1)
    if demes > 1:
        raise NotImplementedError(
            "structured replicates are not handled; run on demes == 1 rows"
        )
    ts = msprime.sim_ancestry(
        samples=n,
        ploidy=1,
        sequence_length=seq_len,
        recombination_rate=rho,
        population_size=Ne,
        record_full_arg=True,
        random_seed=seed,
    )
    return ts.simplify(keep_unary=False)


def clade_set(tree):
    return frozenset(
        frozenset(tree.samples(u)) for u in tree.nodes() if tree.num_children(u) > 0
    )


def moved_samples(simple):
    """
    For every breakpoint at which the sample genealogy changes topology, the
    set of sample ids whose ancestry moved there.

    The moved set is the samples beneath the child node of every edge removed
    or inserted at that breakpoint, taken in the tree on the side where that
    edge is present. Edges that only change their time, with the same child and
    parent, move no lineage and are ignored.
    """
    # aslist() returns independent Tree objects. list(ts.trees()) does not:
    # that iterator advances one object in place, so every element of the list
    # would be the last tree.
    trees = simple.aslist()
    clades = [clade_set(t) for t in trees]

    # samples under every node, per tree, built once
    events = []
    diffs = list(simple.edge_diffs())
    # diffs[j] holds the edges removed and inserted on entering tree j
    for j in range(1, len(trees)):
        if clades[j] == clades[j - 1]:
            continue  # breakpoint with no topology change: invisible to any screen
        _interval, edges_out, edges_in = diffs[j]
        moved = set()
        for e in edges_out:
            if e.child < simple.num_samples:
                moved.add(e.child)
            else:
                moved.update(trees[j - 1].samples(e.child))
        for e in edges_in:
            if e.child < simple.num_samples:
                moved.add(e.child)
            else:
                moved.update(trees[j].samples(e.child))
        if moved:
            events.append((trees[j].interval.left, frozenset(moved)))
    return events


def matching_ceiling(events, n_samples):
    """
    Most events reportable when each sequence carries at most one reported
    event. Maximum bipartite matching, events against sequences.
    """
    if not events:
        return 0
    rows, cols = [], []
    for i, (_bp, moved) in enumerate(events):
        for s in moved:
            rows.append(i)
            cols.append(s)
    graph = csr_matrix(
        (np.ones(len(rows), dtype=np.int8), (rows, cols)),
        shape=(len(events), n_samples),
    )
    match = maximum_bipartite_matching(graph, perm_type="column")
    return int(np.sum(match >= 0))


def random_reporting(events, n_samples, draws, rng):
    """
    Each moved sequence reports one of its own events, drawn uniformly. The
    number of distinct events reported, averaged over draws.
    """
    if not events:
        return 0.0, 0.0
    by_sample = {}
    for i, (_bp, moved) in enumerate(events):
        for s in moved:
            by_sample.setdefault(s, []).append(i)
    counts = []
    for _ in range(draws):
        seen = set()
        for s, ev in by_sample.items():
            seen.add(ev[rng.integers(len(ev))])
        counts.append(len(seen))
    return float(np.mean(counts)), float(np.std(counts))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--draws", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261210)
    ap.add_argument("--limit", type=int, default=0, help="first N rows only, for a probe")
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    rows = list(csv.DictReader(open(args.truth)))
    if args.limit:
        rows = rows[: args.limit]

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "n", "rho_per_site", "replicate", "seed",
        "true_topology_changes_recorded", "true_topology_changes_recomputed",
        "events_with_moved_samples", "ceiling_one_per_sequence",
        "random_reporting_mean", "random_reporting_sd",
        "detected_bp_exact", "detected_parentpair",
        "moved_samples_median", "moved_samples_max", "seconds",
    ]
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for row in rows:
            if int(row.get("demes") or 1) > 1:
                continue
            if row.get("status") not in (None, "", "ok"):
                continue
            t0 = time.time()
            simple = build_arg(row)
            recomputed = sum(
                1 for j, (a, b) in enumerate(
                    zip(
                        [clade_set(t) for t in simple.trees()][:-1],
                        [clade_set(t) for t in simple.trees()][1:],
                    )
                ) if a != b
            )
            events = moved_samples(simple)
            ceiling = matching_ceiling(events, simple.num_samples)
            rmean, rsd = random_reporting(
                events, simple.num_samples, args.draws, rng
            )
            sizes = [len(m) for _bp, m in events] or [0]
            rec = {
                "n": row["n"],
                "rho_per_site": row["rho_per_site"],
                "replicate": row["replicate"],
                "seed": row["seed"],
                "true_topology_changes_recorded": row["true_topology_changes"],
                "true_topology_changes_recomputed": recomputed,
                "events_with_moved_samples": len(events),
                "ceiling_one_per_sequence": ceiling,
                "random_reporting_mean": round(rmean, 2),
                "random_reporting_sd": round(rsd, 2),
                "detected_bp_exact": row.get("detected_bp_exact", ""),
                "detected_parentpair": row.get("detected_parentpair", ""),
                "moved_samples_median": int(np.median(sizes)),
                "moved_samples_max": int(np.max(sizes)),
                "seconds": round(time.time() - t0, 1),
            }
            w.writerow(rec)
            fh.flush()
            print(
                f"n={rec['n']} rho={rec['rho_per_site']} rep={rec['replicate']} "
                f"K={rec['true_topology_changes_recorded']}"
                f"/{recomputed} events={len(events)} ceiling={ceiling} "
                f"random={rmean:.1f} 3seq={rec['detected_bp_exact']} "
                f"({rec['seconds']}s)",
                flush=True,
            )

    prov = {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "msprime": msprime.__version__,
        "tskit": tskit.__version__,
        "truth": args.truth,
        "draws": args.draws,
        "seed": args.seed,
    }
    Path(str(out_path) + ".provenance.json").write_text(json.dumps(prov, indent=2))
    print(json.dumps(prov))


if __name__ == "__main__":
    main()
