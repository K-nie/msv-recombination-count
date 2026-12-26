# S1 pilot: can any prior setting reach the real alignment's variation?

Fixed and committed **before the pilot runs**. The ranges below are the search;
nothing is adjusted after seeing the output.

## The question

The real alignment holds **1,806 variable columns** (two or more A/C/G/T states,
gaps ignored) at a **mean pairwise divergence of 0.0664**. The 300 ABC reference
screens reach at most 1,688, median 1,076, while matching the divergence. So the
reference set matches the data on divergence and misses it on variation. This
pilot asks whether that is a property of the acceptance window, or whether the
prior model cannot produce the real point at all.

Simulation only. **No 3SEQ**, so no p-value table and no AVX2 requirement.

## What is varied, and over what range

Forty draws on a deterministic grid, not random, so the coverage is even and the
run is reproducible from the seeds alone. Three axes, each the one the review
named, with the ABC prior's range in brackets:

| axis | pilot range | ABC prior (scripts/90) |
|---|---|---|
| expansion fold of deme 0 | 1, 10, 100, 1000 | log-uniform 1–100 |
| site-rate Gamma shape | 0.2, 0.5, 2.0, 50 (≈ uniform rates) | log-uniform 0.2–5 |
| target mean pairwise divergence | 0.0664 (the real value), held fixed | uniform 0.055–0.080 |
| mutation rate | set per draw so the simulated divergence hits the target | same |

The expansion fold and the site-rate shape are each pushed **beyond** the ABC
prior's upper end (1000 against 100; 50 against 5), because the question is
whether the model can reach 1,806 at all, not whether the current prior does.

Held at the ABC values: ten demes, per-deme Ne 100, migration 5 × 10⁻⁴,
deme-0 sample share 0.81, expansion onset 110 generations, n = 933,
2,778 sites. ρ is irrelevant to variable-column count and is fixed at
7 × 10⁻⁶.

Grid: 4 expansion folds × 4 shapes = 16 cells, plus a replicate at a second
seed for each = 32, plus 8 draws at the ABC prior's own medians as a control
= **40 draws**. Seeds 20261215 + draw index.

## What is reported

One row per draw: expansion fold, shape, mutation rate, mean pairwise
divergence, and variable columns under **both** conventions (any difference;
two or more A/C/G/T states). The real point (1,806 / 0.0664) is plotted against
them. The pilot answers one question:

**does any setting reach 1,806 variable columns while holding divergence near
0.0664?**

If none does, the prior model cannot produce the real alignment's variation and
the 139 estimate is conditional on a reference set that is systematically less
variable than the data. If some setting does, the acceptance window is the
binding constraint and the reference table can be rebuilt.

No conclusion is drawn beyond that, and no manuscript number changes on this
pilot alone.

## Where it runs

HTCondor on GLBRC, one job, one core, 4 GB, no AVX2 requirement (no 3SEQ).
msprime 1.4.5 / tskit 1.0.4 from `~/abc_reference/env`, the environment the
reference table was built with. Script `cluster/s1_pilot/s1_pilot.py`, submit
file `s1_pilot.sub`. Output `results/tables/s1_pilot_variation.csv`.
