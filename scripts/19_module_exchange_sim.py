#!/usr/bin/env python3
"""
Two tables that previously existed in results/tables with no code behind them,
rebuilt from inputs:

  module_combination_age.csv      per observed module combination, the MRCA of
                                  the genomes carrying it, its clade size and
                                  date, and the two flag columns
  module_exchange_simulation.csv  distinct module combinations produced at the
                                  tips when module exchange is simulated on the
                                  dated genealogy at a range of rates

Run `Rscript scripts/18_module_exchange_sim.R` first; it writes the edge list
this reads.

    python3 scripts/19_module_exchange_sim.py --out-dir results/tables/rebuilt

Outputs go to a directory you name, NOT over the originals, so the rebuilt
tables can be diffed against them and so a concurrent analysis reading the
originals is not disturbed.

The simulation model, stated explicitly because the original was not recorded
-----------------------------------------------------------------------------
The root carries one combination. Along a branch of length t, exchange events
occur as a Poisson process with rate theta per lineage-year. Each event picks
the capsid or the replication side with equal probability and replaces that
side's module with one drawn uniformly from a fixed pool for that side; pool
sizes are the observed 14 capsid and 18 replication groups, so the reachable
state space is the 252 combinations of notes/15. Combinations are then counted
among the 933 tips.

This is a neutral null: exchange is unbiased in side, in partner, and in time,
and every combination is equally viable. It is one defensible model, not a
reconstruction of whatever produced the original table, which cannot be
recovered from the table's numbers alone.
"""

import argparse
import csv
import random
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

THETA_GRID = [0.0, 1e-5, 5e-5, 1e-4, 2.5e-4, 4.9e-4, 1e-3, 2.5e-3, 1e-2]


def load_edges(path):
    rows = list(csv.DictReader(open(path)))
    if not rows:
        sys.exit(f"no edges in {path}")
    children = {}
    parent_of = {}
    length = {}
    is_tip = {}
    tip_label = {}
    year = {}
    for r in rows:
        p, c = int(r["parent"]), int(r["child"])
        children.setdefault(p, []).append(c)
        parent_of[c] = p
        length[c] = float(r["length"])
        is_tip[c] = r["is_tip"] == "1"
        tip_label[c] = r["tip_label"] or None
        year[c] = float(r["child_year"])
        year[p] = float(r["parent_year"])
    root = next(p for p in children if p not in parent_of)
    return children, parent_of, length, is_tip, tip_label, year, root


def preorder(children, root):
    order, stack = [], [root]
    while stack:
        v = stack.pop()
        order.append(v)
        stack.extend(children.get(v, ()))
    return order


# ----------------------------------------------------------------- age table

def combination_age(clusters_csv, children, parent_of, is_tip, tip_label, year,
                    root, out_path):
    rows = list(csv.DictReader(open(clusters_csv)))
    combo_of = {}
    for r in rows:
        combo_of[r["genome"]] = (int(r["cap_group"]), int(r["rep_group"]))

    label_to_node = {lab: nd for nd, lab in tip_label.items() if lab}
    missing = [g for g in combo_of if g not in label_to_node]
    if missing:
        print(f"  warning: {len(missing)} genomes not on the tree, e.g. {missing[:3]}")

    # tips below each node, for clade sizes
    order = preorder(children, root)
    tips_below = defaultdict(set)
    for v in reversed(order):
        if is_tip.get(v, False):
            tips_below[v] = {v}
        else:
            s = set()
            for c in children.get(v, ()):
                s |= tips_below[c]
            tips_below[v] = s

    def path_to_root(nd):
        out = [nd]
        while nd in parent_of:
            nd = parent_of[nd]
            out.append(nd)
        return out

    def mrca(nodes):
        nodes = list(nodes)
        anc = path_to_root(nodes[0])
        anc_set = set(anc)
        for nd in nodes[1:]:
            cur = nd
            while cur not in anc_set:
                cur = parent_of[cur]
            # trim: keep only ancestors at or above cur
            i = anc.index(cur)
            anc = anc[i:]
            anc_set = set(anc)
        return anc[0]

    by_combo = defaultdict(list)
    for g, combo in combo_of.items():
        nd = label_to_node.get(g)
        if nd is not None:
            by_combo[combo].append(nd)

    out = []
    for combo, nodes in by_combo.items():
        cap, rep = combo
        n = len(nodes)
        a = mrca(nodes)
        clade = len(tips_below[a])
        out.append({
            "cap_group": cap,
            "rep_group": rep,
            "n": n,
            "mrca_clade_size": clade,
            "mrca_date": round(year[a], 1),
            "monophyletic": int(clade == n),
            # Reproduces the original column exactly, which is why it is
            # written: it is (cap_group != rep_group), a comparison of two
            # INDEPENDENT numbering schemes. It carries no biological meaning
            # and must not be read as "this combination shows exchange".
            "mismatched": int(cap != rep),
        })
    out.sort(key=lambda d: (-d["n"], d["cap_group"], d["rep_group"]))

    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    print(f"  {len(out)} combinations -> {out_path}")
    return out


# ---------------------------------------------------------------- simulation

def simulate_once(children, length, is_tip, root, theta, n_cap, n_rep, rng):
    state = {root: (0, 0)}
    tip_combos = []
    stack = [root]
    while stack:
        v = stack.pop()
        cap, rep = state[v]
        for c in children.get(v, ()):
            ncap, nrep = cap, rep
            t = length[c]
            if theta > 0 and t > 0:
                k = rng.poisson(theta * t) if hasattr(rng, "poisson") else _pois(theta * t, rng)
                for _ in range(k):
                    if rng.random() < 0.5:
                        ncap = rng.randrange(n_cap)
                    else:
                        nrep = rng.randrange(n_rep)
            state[c] = (ncap, nrep)
            if is_tip.get(c, False):
                tip_combos.append((ncap, nrep))
            else:
                stack.append(c)
    return len(set(tip_combos))


def _pois(lam, rng):
    """Knuth for small lam; normal-ish fallback is unnecessary at these rates."""
    if lam <= 0:
        return 0
    import math
    L = math.exp(-lam)
    k, p = 0, 1.0
    while True:
        p *= rng.random()
        if p <= L:
            return k
        k += 1
        if k > 10000:
            return k


def run_simulation(children, length, is_tip, root, n_cap, n_rep, runs, seed,
                   out_path):
    rng = random.Random(seed)
    out = []
    for theta in THETA_GRID:
        vals = [simulate_once(children, length, is_tip, root, theta,
                              n_cap, n_rep, rng) for _ in range(runs)]
        out.append({
            "theta_per_lineage_year": theta,
            "median_distinct_combinations": int(statistics.median(vals)),
            "min": min(vals),
            "max": max(vals),
            "runs": runs,
        })
        print(f"  theta={theta:<8g} median={out[-1]['median_distinct_combinations']:>4}"
              f"  range {out[-1]['min']}-{out[-1]['max']}")
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)
    print(f"  -> {out_path}")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--edges", default="results/tables/timetree_edges.csv")
    ap.add_argument("--clusters", default="results/tables/module_clusters.csv")
    ap.add_argument("--out-dir", default="results/tables/rebuilt")
    ap.add_argument("--runs", type=int, default=20)
    ap.add_argument("--seed", type=int, default=20261206)
    args = ap.parse_args()

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    children, parent_of, length, is_tip, tip_label, year, root = load_edges(args.edges)
    print(f"tree: {sum(1 for v in is_tip.values() if v)} tips, root node {root}")

    cl = list(csv.DictReader(open(args.clusters)))
    n_cap = len({int(r["cap_group"]) for r in cl})
    n_rep = len({int(r["rep_group"]) for r in cl})
    observed = len({(int(r["cap_group"]), int(r["rep_group"])) for r in cl})
    print(f"modules: {n_cap} capsid, {n_rep} replication; "
          f"{observed} combinations observed of {n_cap * n_rep} possible")

    print("\ncombination age:")
    combination_age(args.clusters, children, parent_of, is_tip, tip_label,
                    year, root, out / "module_combination_age.csv")

    print(f"\nexchange simulation ({args.runs} runs per rate, seed {args.seed}):")
    run_simulation(children, length, is_tip, root, n_cap, n_rep,
                   args.runs, args.seed, out / "module_exchange_simulation.csv")


if __name__ == "__main__":
    main()
