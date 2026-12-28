# Sixty n = 933 screens: where the detection correction holds and where it breaks

Analysis 1 (domain of validity), part two. Submitted to GLBRC on 2026-12-10 as
Condor cluster 155164 (60 jobs, one core and 3 GB each, AVX2 nodes), working
directory `~/validity_sweep`. Write-up: `notes/30_validity_and_design.md`.

Each scenario breaks one assumption of the 40 panmictic calibration screens
(`notes/26`) and keeps n = 933 and the 2,778-nt genome. The recombination rate
was set by local pilots so the true count lands near 100, the real regime.
The mutation rate was set so the alignment resembles the real one: mean
pairwise divergence near 0.067, except in the growth scenarios. There,
matching divergence saturated almost every site (2,740 of 2,778 segregating),
so mu was set to match the polymorphic-column count instead (real 1,283; here
1,350-1,430), and divergence is low (0.005-0.013). That is a stated departure.

| scenario | broken assumption | rho | mu | notes |
|---|---|---|---|---|
| island_m5e-5 | strong structure | 6e-6 | 1.66e-5 | 10 demes, Ne 100 each, observed strain weights |
| island_m5e-3 | weak structure | 4.5e-6 | 3.6e-5 | as above |
| island_even | structure, even sampling | 3.6e-6 | 2.0e-5 | migration 5e-4 |
| island_skew98 | structure, 98% from one deme | 8e-6 | 3.4e-5 | migration 5e-4 |
| growth_g1 | expansion, g·N = 10 | 7e-7 | 1.2e-5 | N0 = 20,000, g = 0.01 |
| growth_g2 | strong expansion, g·N = 50 | 1.4e-6 | 2.5e-5 | star-like trees |
| hotspot_x5 | recombination 5x in nt 1250-1528 | 3.6e-6 | 3.6e-5 | total map length unchanged |
| hotspot_x20 | same, 20x | 3.7e-6 | 3.6e-5 | |
| mutgamma_a0.5 | site rates ~ Gamma(0.5) | 3.3e-6 | 4.0e-5 | per-site RateMap, mean 1 |
| mutgamma_a0.2 | site rates ~ Gamma(0.2) | 3.5e-6 | 5.4e-5 | |

The island model with migration 5e-4 and observed weights was already run
(`cluster/sim933_gap_island`), and is the middle of the structure axis.

Not tested: different rates on different lineages. msprime has no
lineage-specific recombination or mutation rate, and a hand-written one would
break the project's standard-tools rule.

island_m5e-5 alignments carry 1,490-2,000 polymorphic columns. If any of those
screens needed Hogan-Siegmund approximated p-values, scripts/22's ingest flags
it (`pvals_approximated > 0`) and scripts/84 drops it.

## Reproduce the alignments

    ~/miniconda3/envs/slim_env/bin/python scripts/86_validity_sweep_sim.py \
      --scenario all --reps 6 --emit cluster/validity_sweep/fasta \
      --rho "island_m5e-5=6e-6,island_m5e-3=4.5e-6,island_even=3.6e-6,island_skew98=8e-6,growth_g1=7e-7,growth_g2=1.4e-6,hotspot_x5=3.6e-6,hotspot_x20=3.7e-6,mutgamma_a0.5=3.3e-6,mutgamma_a0.2=3.5e-6" \
      --mu "island_m5e-5=1.66e-5,island_m5e-3=3.6e-5,island_even=2.0e-5,island_skew98=3.4e-5,growth_g1=1.2e-5,growth_g2=2.5e-5,hotspot_x5=3.6e-5,hotspot_x20=3.6e-5,mutgamma_a0.5=4.0e-5,mutgamma_a0.2=5.4e-5"

Default seed 20261211, incremented by 7 per replicate. msprime 1.4.5 and
tskit 1.0.4, Python 3.15.2 (slim_env). Log: `emit.log`.

## Submit and collect

    tar czf /tmp/vs.tgz --exclude fasta -C cluster validity_sweep
    scp /tmp/vs.tgz <user>@<submit-host>:~/ && ssh <user>@<submit-host> 'tar xzf vs.tgz && cd validity_sweep \
        && tar xzf fasta.tar.gz && mkdir -p logs && condor_submit recomb.sub'

`run_3seq.sh` is the fixed wrapper (md5 fd25edcb05ed83e066d774293dbcb423),
3SEQ 1.8 from `~/msv_recomb/env`. A screen is complete when its `.3s.log`
says "Log saved". To collect, copy `~/validity_sweep/v_*` and the
`fasta/*.truth.json` files into `results/validity_sweep/`, then score them
with the ingest and blind-inversion steps given in `notes/30`.
