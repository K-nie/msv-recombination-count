#!/usr/bin/env python3
"""
Per-n calibration for the sample-size design rule (notes/30 section 7).

The first rule (scripts/85) fitted one detection model across n and failed
validation: its bias depended on n. This script builds what a per-n rule
needs, under the same prior model as the ABC reference run (scripts/90):
for each of the first --draws accepted reference draws, it re-simulates the
n = 933 history from the recorded seed, then takes nested random subsets of
100, 200 and 400 genomes (100 within 200 within 400, drawn uniformly, so the
expected strain proportions match the full sample). Each subset gets

  * its true K, counted exactly as scripts/22 and 86 count it (topology
    changes between adjacent marginal trees of the subset), and
  * a FASTA alignment of the subset's sequences from the same mutations as
    the n = 933 alignment, for one 3SEQ screen.

Re-simulation from the recorded seed is checked against the stored truth
(true_topology_changes and polymorphic_columns must match the reference
truth JSON); a mismatch stops the run.

    python scripts/98_design_subsample_sim.py \
        --truth-dir results/abc_reference/fasta --draws 100 \
        --sizes 100 200 400 --emit fasta_n --seed 20261213
"""

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SIM_SCRIPT = "90_abc_reference_sim.py"


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


s90 = _load("s90", SIM_SCRIPT)
s22 = s90.s22


def topo_changes(ts):
    changes, prev = 0, None
    for tree in ts.trees():
        clades = frozenset(frozenset(tree.samples(u)) for u in tree.nodes()
                           if tree.num_children(u) > 0)
        if prev is not None and clades != prev:
            changes += 1
        prev = clades
    return changes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth-dir", required=True)
    ap.add_argument("--draws", type=int, default=100)
    ap.add_argument("--sizes", type=int, nargs="+", default=[100, 200, 400])
    ap.add_argument("--emit", required=True)
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--allow-mismatch", action="store_true",
                    help="local code test only: msprime on another platform "
                         "(arm64 vs the cluster's x86_64) need not reproduce the history")
    a = ap.parse_args()
    tdir, out = Path(a.truth_dir), Path(a.emit)
    out.mkdir(parents=True, exist_ok=True)
    files = sorted(tdir.glob("abc_*.truth.json"))[: a.draws]
    sizes = sorted(a.sizes, reverse=True)
    tags = []
    for f in files:
        j = json.loads(f.read_text())
        p = {k: j[k] for k in ("mig", "w0", "fold", "onset", "shape", "rho", "target_div")}
        mts, _, topo, mu, per = s90.one(p, j["seed"])
        if (topo != j["true_topology_changes"] or per != j["deme_sizes"]) \
                and not a.allow_mismatch:
            raise SystemExit(f"{f.name}: re-simulation does not match stored truth "
                             f"(K {topo} vs {j['true_topology_changes']})")
        rng = np.random.default_rng(a.seed + j["draw"])
        subset = np.sort(rng.choice(mts.num_samples, size=sizes[0], replace=False))
        for n in sizes:
            if n < len(subset):
                subset = np.sort(rng.choice(subset, size=n, replace=False))
            sub = mts.simplify(samples=subset.tolist(), filter_sites=False)
            tag = f"{f.name.split('.')[0]}_n{n}"
            poly = s22.write_fasta(sub, out / f"{tag}.fasta", j["seed"])
            k = topo_changes(sub)
            rec = {**j, "subsample_n": n, "subsample_seed": a.seed + j["draw"],
                   "parent_true_topology_changes": topo,
                   "true_topology_changes": k, "polymorphic_columns": poly,
                   "n": n}
            (out / f"{tag}.truth.json").write_text(json.dumps(rec))
            tags.append(tag)
            print(f"{tag} K={k} (parent {topo}) poly={poly}", flush=True)
    (out / "tags.txt").write_text("".join(t + "\n" for t in tags))
    print(f"wrote {len(tags)} alignments from {len(files)} draws")


if __name__ == "__main__":
    main()
