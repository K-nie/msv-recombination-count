# The true no-exchange null: statistic and conditioning rule

Fixed and committed **before the run**. Replaces `STATISTIC.md`, whose model was
wrong: it evolved the two labels independently with recurrent states, which is
free exchange, and produced combination counts above the clonal ceiling of 28.
That is the null `notes/20` withdrew. Those files are labelled withdrawn and
kept only as a record.

## The model, which is scripts/34 unchanged

`scripts/34_threshold_depth_simulation.py` already implements the right thing
and is used **as it stands**, with no edit:

- **one shared clonal history** on the real dated tree
  (`results/msv_timetree.nex`), so both genome halves descend through the same
  genealogy and no exchange occurs anywhere;
- sequences evolved down that tree under a strict clock, Jukes–Cantor with
  gamma(1) rate heterogeneity, per half;
- **module labels taken from threshold cuts** of the simulated identity matrix,
  by the same complete linkage at 94% identity that defines the real modules —
  not drawn as a character, which is what made the withdrawn run wrong.

Scenario **C**, rates tuned so the mean module counts land near the observed 12
and 17 (`--rates C=6.2e-5,9.0e-5`), is the one conditioned on. This is the
scenario `notes/23` reports.

## The statistics

Computed by `scripts/34` itself, per replicate:

- ***N*** — occupied combinations of the capsid-side and replication-side
  module labels across the 933 tips. Observed **20**.
- ***Δ*** — branches on which both labels change at once, from the
  minimum-change reconstruction of each label and of the pair. Observed **9**.

## The conditioning rule

A draw is **retained** when it returns **exactly 12 capsid-side and exactly 17
replication-side modules**. The run continues until **2,000 retained draws**
exist, capped at 200,000 attempted. `notes/23` reached 16 retained in 200
attempts, about 8%, so 2,000 retained implies roughly 25,000 attempts.

## Reported

From the retained draws: the full distributions of *N* and Δ, their medians and
ranges, and

    P(N >= 20)    = (1 + #{N_sim >= 20}) / (1 + n_retained)
    P(Delta <= 9) = (1 + #{Delta_sim <= 9}) / (1 + n_retained)

one-sided in the directions the observations fall, add-one form. Attempted and
retained counts, every seed, and the R, Python and package versions are recorded
with the output.

**Expected, from `notes/23`:** *N* = 17 and Δ = 11 in every retained draw at 16
draws, with the unconditioned scenario-C means 16.7 and 11.2 [8, 14]. If the
2,000-draw run reproduces that, the depth-only value of 17 stands and the
observed 20 is three above it, as the Discussion says. If it does not, the
Discussion sentence changes.

## What this does not settle

The conditioning statistic is not ancillary for exchange; Δ is counted on a tree
with a third of its internal branches collapsed to zero length; and the greedy
partition is still not carried through. Those stay open.

## Where it runs

HTCondor on GLBRC, never the login node. `scripts/34` needs numpy, scipy and
dendropy (through `scripts/31`), so a conda environment is built there in its own
Condor job first. Script `cluster/depth_null/noex_null.sh`, submit file
`noex_null.sub`. Output `results/tables/noex_null_*.csv`.

---

## Result (2026-12-20)

HTCondor 159890, exit 0, 8,572 s on a worker node, 4 cores. An earlier attempt
(159874) failed at 555 s because the wrapper named the wrong output file;
`scripts/34` itself was not touched. Environment built in its own job (159873):
**Python 3.11.18, numpy 2.4.6, scipy 1.17.1, dendropy 5.1.3**, the versions the
Mac uses. Inputs by md5: `34_threshold_depth_simulation.py`
591f196cc35fd9adb0c8cc0df79f4b88, `31_module_combination_theory.py`
59e88b714b0e6391086d4660cd4c9b5e, `msv_timetree.nex`
413c535bea4a42c910640d57c045e25a, `msv_935.aln.fasta`
4ead9fd67bbe0b320527c7f9dfb3ef23. Fifteen batches of 1,200 replicates, seeds
20262220 then +1000 per batch to 20276220. Draws:
`results/tables/noex_null_all_draws.csv` (md5 6f20dade6bc9b8c00da323c8055641cf).

**18,000 scenario-C draws attempted, 2,014 retained** on the (12, 17) rule
(11.2%).

### Conditioned, the 2,014 draws returning exactly 12 and 17 modules

| statistic | observed | median | range | distribution |
|---|---|---|---|---|
| *N* | **20** | 17 | 17–19 | 17 = 1,982; 18 = 31; 19 = 1 |
| Δ | **9** | 11 | 9–11 | 11 = 1,982; 10 = 31; 9 = 1 |

- **N ≥ 20: 0 of 2,014.** Not *P* = 0: with no event in 2,014 draws the
  one-sided upper bound is **3/2,014 = 0.0015** (the rule-of-three bound).
- **Δ ≤ 9: 1 of 2,014**, *P* = (1 + 1)/(1 + 2,014) = **0.0010**.

### Unconditioned, all 18,000 scenario-C draws

| statistic | median | range | distribution |
|---|---|---|---|
| *N* | 17 | 13–21 | 13=1, 14=134, 15=2190, 16=5730, 17=6385, 18=3008, 19=511, 20=39, 21=2 |
| Δ | 11 | 7–15 | 7=12, 8=298, 9=1676, 10=4119, 11=5741, 12=4487, 13=1527, 14=137, 15=3 |

- N ≥ 20: 41 of 18,000. Δ ≤ 9: 1,986 of 18,000, *P* = 0.1104.

The unconditioned set is the looser comparison: it lets the module counts drift
from 12 and 17, and a draw returning 18 or 19 capsid modules can reach N = 20
without any exchange. Conditioning on the observed counts is what isolates the
question.

### What this settles

The depth-only value of *N* is **17**, in 98.4% of conditioned draws, and the
observed 20 lies above the whole conditioned distribution. `notes/23` reported
the same from 16 draws; 2,014 draws give it a bound. The free-exchange run of
`STATISTIC.md` remains withdrawn.
