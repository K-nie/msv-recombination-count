#!/usr/bin/env python3
"""
Reference table for the ABC estimate of the real screen's event count
(notes/30 section 5): n = 933 known-truth alignments with parameters drawn
from priors, for 3SEQ screening on GLBRC.

Model. A ten-deme island model (msprime 1.4.5, haploid), sampled 933 genomes
with deme 0 standing in for MSV-A. Deme 0 can carry a recent exponential
expansion, which is the feature the first ABC run lacked: only expansion
screens reached the real singleton-signature share (notes/30 section 4).

Priors (one draw per replicate, all independent):
  migration rate m      log-uniform 2e-4 .. 1e-2  (5e-5 gave approximated
                        3SEQ p-values in the sweep, so it is excluded)
  deme-0 sample share   uniform 0.60 .. 0.98; the other 9 demes share the rest
                        in the observed minor-strain proportions 66:38:31:12:7:5:4:2:2
  expansion fold F      log-uniform 1 .. 100 (F = 1 is no expansion)
  expansion onset T     uniform 20 .. 200 generations; deme 0 grows from 100
                        to 100 F over T generations, constant before that
  site-rate shape a     log-uniform 0.2 .. 5 (Gamma, mean 1; 5 is near-uniform)
  rho                   log-uniform 1.5e-6 .. 2e-5 per site per generation
  target divergence     uniform 0.055 .. 0.080 (real 0.067); mu is set from the
                        simulated pairwise branch length so the expected mean
                        pairwise divergence equals it

Acceptance. A draw is kept only if its alignment has 900-1,700 variable
columns and true K in 30-500. Rejected draws are logged with the reason, so
the effective prior can be reported.

The count comes from write_fasta() in scripts/22: a column is variable when it
holds more than one distinct character. Simulated sequences carry only A, C, G
and T, so for them that is the same as two or more A/C/G/T states; the rule has
no gap or ambiguity handling because simulated data never needs it. The real
alignment does, and its count depends on the convention (corrected 2026-12-15):

    1,921  any difference, gaps counted as a state
    1,806  two or more A/C/G/T states, gaps ignored  <- the like-for-like count
    1,293  parsimony-informative (minor ACGT state in two or more sequences)

Earlier versions of this file gave "real 1,283" here. That is wrong: 1,283 is
the maximum of the 40 simulated n = 933 calibration screens, not a measurement
of the real alignment. The upper bound of 1,700 therefore sits BELOW the real
alignment's like-for-like count of 1,806, and no accepted draw reaches it (the
300 kept screens run 901-1,688, median 1,076).

    ~/miniconda3/envs/slim_env/bin/python scripts/90_abc_reference_sim.py \
        --accept 300 --emit cluster/abc_reference/fasta --seed 20261212
    ... --pilot 30   (no files, summary of what the priors give)
"""

import argparse
import importlib.util
import json
import math
from pathlib import Path

import msprime
import numpy as np

HERE = Path(__file__).resolve().parent


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


s22 = _load("s22", "22_sim_recomb_truth.py")
s86 = _load("s86", "86_validity_sweep_sim.py")

N, SEQ_LEN, NE_DEME = 933, 2778, 100.0
MINOR = [66, 38, 31, 12, 7, 5, 4, 2, 2]


def draw(rng):
    return {"mig": float(math.exp(rng.uniform(math.log(2e-4), math.log(1e-2)))),
            "w0": float(rng.uniform(0.60, 0.98)),
            "fold": float(math.exp(rng.uniform(0.0, math.log(100.0)))),
            "onset": float(rng.uniform(20, 200)),
            "shape": float(math.exp(rng.uniform(math.log(0.2), math.log(5.0)))),
            "rho": float(math.exp(rng.uniform(math.log(1.5e-6), math.log(2e-5)))),
            "target_div": float(rng.uniform(0.055, 0.080))}


def demography(p):
    g = math.log(p["fold"]) / p["onset"] if p["fold"] > 1 else 0.0
    sizes = [NE_DEME * p["fold"]] + [NE_DEME] * 9
    dem = msprime.Demography.isolated_model(sizes, growth_rate=[g] + [0.0] * 9)
    dem.set_symmetric_migration_rate([f"pop_{i}" for i in range(10)], p["mig"])
    if g > 0:
        dem.add_population_parameters_change(time=p["onset"], initial_size=NE_DEME,
                                             growth_rate=0.0, population="pop_0")
    dem.sort_events()
    return dem


def sample_sizes(w0):
    tot = sum(MINOR)
    weights = [w0 * tot / (1 - w0)] + MINOR
    return s22.unbalanced_sizes(N, weights)


def one(p, seed):
    per = sample_sizes(p["w0"])
    ts = msprime.sim_ancestry(samples={f"pop_{i}": per[i] for i in range(10)},
                              demography=demography(p), ploidy=1,
                              sequence_length=SEQ_LEN, recombination_rate=p["rho"],
                              record_full_arg=True, random_seed=seed)
    simple, re_ev, topo = s86.truth_counts(ts)
    branch = float(simple.diversity(mode="branch", span_normalise=True))
    mu = p["target_div"] / branch
    rng = np.random.default_rng(seed + 2)
    r = rng.gamma(p["shape"], 1.0 / p["shape"], SEQ_LEN)
    rate = msprime.RateMap(position=np.arange(SEQ_LEN + 1), rate=mu * r)
    mts = msprime.sim_mutations(simple, rate=rate, model=msprime.JC69(),
                                random_seed=seed + 1)
    return mts, re_ev, topo, mu, per


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--accept", type=int, default=300)
    ap.add_argument("--pilot", type=int, default=0)
    ap.add_argument("--emit", default=None)
    ap.add_argument("--seed", type=int, default=20261212)
    ap.add_argument("--max-draws", type=int, default=5000)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    out = Path(a.emit) if a.emit else None
    if out:
        out.mkdir(parents=True, exist_ok=True)
    kept, tried, log = [], 0, []
    target = a.pilot or a.accept
    while len(kept) < target and tried < a.max_draws:
        tried += 1
        p = draw(rng)
        seed = a.seed + 11 * tried
        mts, re_ev, topo, mu, per = one(p, seed)
        div = float(mts.diversity(span_normalise=True))
        if a.pilot:
            poly = mts.num_sites  # segregating sites, close to polymorphic columns
        else:
            tag = f"abc_{tried:04d}"
            poly = s22.write_fasta(mts, out / f"{tag}.fasta", seed)
        reason = ("ok" if 900 <= poly <= 1700 and 30 <= topo <= 500 else
                  "poly_out_of_range" if not 900 <= poly <= 1700 else "K_out_of_range")
        rec = {**p, "draw": tried, "seed": seed, "mu_per_site": mu, "deme_sizes": per,
               "n": N, "mean_pairwise_divergence": round(div, 5),
               "polymorphic_columns": poly, "true_re_events": re_ev,
               "true_topology_changes": topo, "accept": reason}
        log.append(rec)
        print(f"draw {tried:4d} {reason:18s} K={topo:4d} poly={poly:5d} div={div:.4f} "
              f"m={p['mig']:.1e} w0={p['w0']:.2f} F={p['fold']:.1f} T={p['onset']:.0f} "
              f"a={p['shape']:.2f} rho={p['rho']:.1e}", flush=True)
        if reason == "ok":
            kept.append(rec)
            if out:
                (out / f"abc_{tried:04d}.truth.json").write_text(json.dumps(rec))
        elif out:
            (out / f"abc_{tried:04d}.fasta").unlink(missing_ok=True)
    print(f"\nkept {len(kept)} of {tried} draws")
    if out:
        (out / "tags.txt").write_text("".join(f"abc_{r['draw']:04d}\n" for r in kept))
        (out.parent / "draws_log.json").write_text(json.dumps(log))


if __name__ == "__main__":
    main()
