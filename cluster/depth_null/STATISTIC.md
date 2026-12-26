# Depth-only no-exchange null: statistic and conditioning rule

Fixed and committed **before the run**. Nothing below is adjusted after seeing
the draws.

## Why this run exists

The threshold-module comparison currently rests on **16** of 200 tuned draws
that return both observed module counts. With 16 draws the smallest attainable
one-sided Monte Carlo *P* is 1/17 = 0.059, so the comparison cannot reach
conventional significance however extreme the observation — a point three
reviewers made independently, and which Note S6 half-concedes ("no tail
probability available"). This run raises the conditional set to at least 2,000
draws so a tail probability exists.

## The statistics

Both are counted on the dated tree, exactly as `scripts/module_null_tree.R`
counts them for the observed data:

- ***N*** — the number of occupied combinations of the capsid-side and
  replication-side module labels across the 933 tips. Observed: **20**.
- ***Δ*** — the number of branches on which both labels change at once, from
  the minimum-change (Sankoff) reconstruction of each label and of their pair,
  Δ = *s*_cap + *s*_rep − *s*_joint. Observed: **9**.

## The null

Each half's module label evolves down the dated tree as a discrete character
under an equal-rates Markov model, the two halves simulated **independently of
each other on the same tree**. That is free exchange with a realistic
genealogy: labels are inherited clonally and switch at some rate, but a
lineage's capsid module says nothing about its replication module. This is the
model `scripts/module_null_tree.R` already implements; only the number of draws
and the conditioning change here.

## The conditioning rule, stated in advance

A draw is **retained** when it returns **exactly 12 capsid-side modules and
exactly 17 replication-side modules**, the observed counts. This is the same
rule the 16-draw comparison used. Retained draws form the conditional null.

The switching rates are calibrated as in `scripts/module_null_tree.R`, then the
simulation runs until **at least 2,000 retained draws** exist, capped at
400,000 attempted draws. If the cap is reached first, the run reports how many
were retained and the comparison is made on those, with the shortfall stated.

## The reported numbers

From the retained draws only:

    P(N >= 20)  = (1 + #{N_sim >= 20}) / (1 + n_retained)
    P(Delta <= 9) = (1 + #{Delta_sim <= 9}) / (1 + n_retained)

one-sided in the directions the observation falls, with the add-one form so
neither can be reported as zero. The unconditional distribution over **all**
attempted draws is reported alongside, since the conditioning on (12, 17) is
not ancillary for exchange — a point the review raised and which this run does
not resolve, only quantifies.

Also reported: the retained fraction, the median and range of *N* and Δ in the
retained set, and the same for the unconditional set.

## What is not claimed

This run gives the threshold-module comparison a tail probability. It does not
address the three other objections to that analysis: that the conditioning
statistic is not ancillary, that Δ is counted on a tree with a third of its
internal branches collapsed to zero length, and that the greedy partition is
never carried through. Those stay open.

## Where it runs

HTCondor on GLBRC, one job, one core. R with `ape`; no 3SEQ, so no AVX2
requirement. Script `cluster/depth_null/depth_null.R`, submit file
`depth_null.sub`. Output `results/tables/depth_null_2000.csv` plus a summary.

---

## WITHDRAWN: free exchange, recurrent labels, not for the paper

The run below is **not usable for the manuscript** and must not be cited in it.
Its null lets each half's label evolve independently with recurrent states, which
produces a median of 49 occupied combinations — **above the clonal ceiling of 28**
(`envelope_high = k_cap + k_rep - 1 = 12 + 17 - 1`). A null that exceeds what
clonal inheritance can produce is the free-exchange comparison `notes/20`
withdrew for exactly that reason. The files are kept as a record of what was run.

The true no-exchange null is specified in `STATISTIC_v2.md` and run separately.

## Result of the withdrawn run (2026-12-17)

Cluster 159089, exit 0. 6,049 draws attempted, **2,000 retained** on the
(12, 17) rule, in 36 minutes. R 4.4.2, ape 5.8.1, phangorn 2.12.1.

| statistic | observed | retained median | range | one-sided *P* |
|---|---|---|---|---|
| *N* | 20 | 49 | 34–67 | **P(N ≤ 20) = 0.0005** |
| Δ | 9 | 5 | 0–13 | P(Δ ≥ 9) = 0.081 |

**The specification above named the wrong null, and the run executed what it
said.** It describes each half's label evolving "independently of each other on
the same tree" and calls that "free exchange with a realistic genealogy" — which
is correct — and then labels the whole thing the "depth-only no-exchange null",
which it is not. Those are opposite models. The run therefore reproduces the
existing free-exchange null of `scripts/module_null_tree.R`, whose 1,000 stored
draws give 46–54 combinations, at 2,000 retained draws instead.

**The depth-only comparison needs no Monte Carlo.** It is analytic:
`module_combination_theory.csv` gives equation (4)'s envelope as *N* = **17 to
28**, with the observed 20 inside it. There is no sampling distribution to take
a tail probability from, which is why none exists in Note S6.

**What the run is good for.** It supplies the tail probability the free-exchange
comparison lacked: conditioned on the observed module counts, 20 occupied
combinations is below all 2,000 draws, *P* ≤ 0.0005, where the earlier figure
rested on 16 draws and could not go below 0.059. Δ = 9 is not extreme against
the same null (*P* = 0.081).

**One thing this exposes in the manuscript.** The Discussion says the observed
*N* = 20 stands "three above the depth-only value of 17". The depth-only
prediction is the range 17–28, not the point 17, so 20 sits inside it rather
than above it. That wording needs fixing in v43 whatever is done about the null.
