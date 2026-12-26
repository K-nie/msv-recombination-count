#!/usr/bin/env python3
"""
Analysis 1, part two: simulate the known-truth alignments for the
assumption-violation sweep of the n = 933 detection correction.

Each scenario breaks one assumption of the calibration set (40 panmictic,
constant-size, uniform-rate replicates, notes/26) and keeps everything else
as close to the real screen as can be arranged: n = 933, genome 2,778 nt,
recombination rate chosen so the true count K lands near the real estimate
(~100), and the mutation rate scaled so the mean pairwise divergence matches
the real alignment (0.067). The 3SEQ screen runs on GLBRC; the ingest and
the blind test reuse scripts/22 (collapsing) and scripts/84 (inversion).

Scenarios (one assumption broken in each):
  island_m5e-5     ten-deme island, observed strain weights, migration 5e-5
  island_m5e-3     same, migration 5e-3            (5e-4 already run)
  island_even      migration 5e-4, equal sampling across demes
  island_skew98    migration 5e-4, 98% of genomes from one deme
  growth_g1        panmictic, exponential growth, N(t) = N0 exp(-g t), g*N0 = 10
  growth_g2        same, g*N0 = 50 (star-like trees, like the MSV-A expansion)
  hotspot_x5       recombination 5x in one 278-nt window, total map length
                   unchanged (breakpoints cluster, signatures collide)
  hotspot_x20      same, 20x
  mutgamma_a0.5    among-site mutation rate ~ Gamma(0.5), mean 1
  mutgamma_a0.2    same, shape 0.2

Not covered: among-LINEAGE rate variation. msprime has no lineage-specific
recombination or mutation rate, and writing one by hand would break the
project rule on standard tools. It is stated as untested.

Modes
  --pilot   ARG + mutations only, no files: reports K, divergence and
            polymorphic columns for a scenario at given rho/mu values.
  --emit    writes <tag>.fasta and <tag>.truth.json for the cluster, with the
            truth fields of scripts/22 plus the scenario parameters.

    ~/miniconda3/envs/slim_env/bin/python scripts/86_validity_sweep_sim.py \
        --pilot --scenario growth_g1 --rho 3e-6,6e-6 --reps 2
"""

import argparse
import importlib.util
import json
from pathlib import Path

import msprime
import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("s22", HERE / "22_sim_recomb_truth.py")
s22 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s22)

SEQ_LEN = 2778
N = 933
OBS_WEIGHTS = [760, 66, 38, 31, 12, 7, 5, 4, 2, 2]

SCEN = {
    "island_m5e-5":  {"kind": "island", "mig": 5e-5, "weights": OBS_WEIGHTS},
    "island_m5e-3":  {"kind": "island", "mig": 5e-3, "weights": OBS_WEIGHTS},
    "island_even":   {"kind": "island", "mig": 5e-4, "weights": [1] * 10},
    "island_skew98": {"kind": "island", "mig": 5e-4,
                      "weights": [914, 3, 2, 2, 2, 2, 2, 2, 2, 2]},
    "growth_g1":     {"kind": "growth", "gN": 10.0},
    "growth_g2":     {"kind": "growth", "gN": 50.0},
    "hotspot_x5":    {"kind": "hotspot", "fold": 5.0},
    "hotspot_x20":   {"kind": "hotspot", "fold": 20.0},
    "mutgamma_a0.5": {"kind": "mutgamma", "shape": 0.5},
    "mutgamma_a0.2": {"kind": "mutgamma", "shape": 0.2},
}
NE_PANMICTIC = 1000.0      # scripts/22 default, used by the calibration set
NE_DEME = 100.0            # per-deme size that matched divergence (sim933_gap_island)
HOT_START, HOT_END = 1250, 1528   # one 10% window; position is arbitrary


def rec_map(rho, fold):
    """Hotspot of `fold`x over 10% of the genome, same total map length."""
    w = (HOT_END - HOT_START) / SEQ_LEN
    base = rho / (1 - w + fold * w)
    return msprime.RateMap(position=[0, HOT_START, HOT_END, SEQ_LEN],
                           rate=[base, base * fold, base])


def ancestry(sc, rho, seed):
    c = SCEN[sc]
    kw = dict(sequence_length=SEQ_LEN, ploidy=1, record_full_arg=True,
              random_seed=seed)
    if c["kind"] == "island":
        dem = s22.island_demography(10, NE_DEME, c["mig"])
        per = s22.unbalanced_sizes(N, c["weights"])
        return msprime.sim_ancestry(
            samples={f"pop_{i}": per[i] for i in range(10)},
            demography=dem, recombination_rate=rho, **kw)
    if c["kind"] == "growth":
        g = c["gN"] / NE_PANMICTIC
        # present-day size chosen so the pairwise coalescent time is of the
        # same order as the constant-size case; mu is rescaled afterwards
        # anyway, so only the tree SHAPE is the manipulated variable
        dem = msprime.Demography()
        dem.add_population(name="pop_0", initial_size=NE_PANMICTIC * 20,
                           growth_rate=g)
        return msprime.sim_ancestry(samples={"pop_0": N}, demography=dem,
                                    recombination_rate=rho, **kw)
    if c["kind"] == "hotspot":
        return msprime.sim_ancestry(samples=N, population_size=NE_PANMICTIC,
                                    recombination_rate=rec_map(rho, c["fold"]),
                                    **kw)
    return msprime.sim_ancestry(samples=N, population_size=NE_PANMICTIC,
                                recombination_rate=rho, **kw)


def truth_counts(ts):
    """Exactly the two counts of scripts/22.simulate()."""
    re_nodes = int(np.sum((ts.tables.nodes.flags & msprime.NODE_IS_RE_EVENT) != 0))
    simple = ts.simplify(keep_unary=False)
    changes, prev = 0, None
    for tree in simple.trees():
        clades = frozenset(frozenset(tree.samples(u)) for u in tree.nodes()
                           if tree.num_children(u) > 0)
        if prev is not None and clades != prev:
            changes += 1
        prev = clades
    return simple, re_nodes // 2, changes


def mutate(sc, simple, mu, seed):
    c = SCEN[sc]
    if c["kind"] == "mutgamma":
        rng = np.random.default_rng(seed + 2)
        r = rng.gamma(c["shape"], 1.0 / c["shape"], SEQ_LEN)
        rate = msprime.RateMap(position=np.arange(SEQ_LEN + 1), rate=mu * r)
        return msprime.sim_mutations(simple, rate=rate, model=msprime.JC69(),
                                     random_seed=seed + 1)
    return msprime.sim_mutations(simple, rate=mu, model=msprime.JC69(),
                                 random_seed=seed + 1)


def one(sc, rho, mu, seed):
    ts = ancestry(sc, rho, seed)
    simple, re_ev, topo = truth_counts(ts)
    mts = mutate(sc, simple, mu, seed)
    return mts, re_ev, topo


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scenario", required=True,
                    help="comma-separated scenario names, or 'all'")
    ap.add_argument("--rho", required=True, help="comma-separated, or "
                    "scenario=rho pairs when several scenarios are given")
    ap.add_argument("--mu", default="3.6e-5",
                    help="as --rho; 3.6e-5 is the scripts/22 default")
    ap.add_argument("--reps", type=int, default=6)
    ap.add_argument("--seed", type=int, default=20261211)
    ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--emit", default=None, metavar="DIR")
    a = ap.parse_args()

    scen = list(SCEN) if a.scenario == "all" else a.scenario.split(",")

    def per_scen(arg):
        if "=" in arg:
            return {k: float(v) for k, v in (x.split("=") for x in arg.split(","))}
        vals = [float(x) for x in arg.split(",")]
        return {s: vals for s in scen} if a.pilot else {s: vals[0] for s in scen}

    rhos, mus = per_scen(a.rho), per_scen(a.mu)
    tags = []
    seed = a.seed
    for s in scen:
        rr = rhos[s] if isinstance(rhos[s], list) else [rhos[s]]
        for rho in (rr if a.pilot else rr[:1]):
            mu = mus[s][0] if isinstance(mus[s], list) else mus[s]
            for rep in range(a.reps):
                seed += 7
                tag = f"v_{s}_r{rho:g}_{rep}"
                if a.emit:
                    out = Path(a.emit)
                    out.mkdir(parents=True, exist_ok=True)
                    tp = out / f"{tag}.truth.json"
                    if tp.exists():
                        tags.append(tag)
                        continue
                mts, re_ev, topo = one(s, rho, mu, seed)
                div = float(mts.diversity(span_normalise=True))
                rec = {"scenario": s, **{k: v for k, v in SCEN[s].items()
                                         if k != "weights"},
                       "weights": SCEN[s].get("weights"),
                       "n": N, "rho_per_site": rho, "mu_per_site": mu,
                       "replicate": rep, "seed": seed,
                       "mean_pairwise_divergence": round(div, 5),
                       "segregating_sites": mts.num_sites,
                       "true_re_events": re_ev, "true_topology_changes": topo}
                if a.emit:
                    rec["polymorphic_columns"] = s22.write_fasta(
                        mts, out / f"{tag}.fasta", seed)
                    tp.write_text(json.dumps(rec))
                    tags.append(tag)
                print(f"{tag} K={topo} RE={re_ev} div={div:.4f} "
                      f"segsites={mts.num_sites}"
                      + (f" poly={rec['polymorphic_columns']}" if a.emit else ""),
                      flush=True)
    if a.emit:
        with open(Path(a.emit) / "tags.txt", "w") as fh:
            fh.write("\n".join(tags) + "\n")
        print(f"wrote {len(tags)} replicates to {a.emit}")


if __name__ == "__main__":
    main()
