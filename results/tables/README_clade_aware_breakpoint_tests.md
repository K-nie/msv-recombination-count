# Clade-aware tests of the SIR breakpoint enrichment

## The question

Table 5 and Figure 8 collapse the screen's 933 rows to distinct recombination
events. That removes the pseudoreplication a clade causes at the sequence level:
an event carried by 587 genomes is counted once rather than 587 times. The tests
then treat those distinct events as independent units. The permutation relocates
whole events as rigid units, and the confidence interval is a cluster bootstrap
over whole events, because the two breakpoints of one event are not independent.

Events are not independent of each other. Two nested events in the same clade
share ancestry. Nothing in the manuscript or the supplement tested whether that
dependence changes the SIR result, and it is the phylogeny question a reviewer
can put to §3.4.

This analysis answers two things, in order.

1. Is there dependence to correct? If breakpoint position and SIR occupancy
   carry no phylogenetic signal across events, treating events as independent is
   justified by the data rather than only assumed.
2. Does the enrichment survive when the unit of resampling is the clade rather
   than the event?

An event's place on the tree is taken as the most recent common ancestor of the
genomes carrying it. That is where it sits in the ancestry by construction,
since every carrier descends from the lineage the event happened on.

## Inputs

| Input | What it is |
|---|---|
| `results/recombination_full/msv933_3seq_triplets.csv` | the 3SEQ 1.8.0 build 210224 screen of the 933 genomes, one row per flagged sequence |
| `data/processed/msv_935.aln.fasta` | the MAFFT v7.526 alignment, 2,778 columns, used for the informative-site density |
| `results/msv_timetree.nwk` | the dated tree of the 933 genomes (IQ-TREE 3.1.4 then LSD2) |
| `scripts/50b_sir_enrichment_genbank_coords.py` | imported, not copied: the region map, breakpoint parsing, midpoint placement and informative-site density that produced the published fold |

## Commands

```bash
python3 scripts/114_event_clade_table.py --level strain_pair_bp
python3 scripts/114_event_clade_table.py --level signature_exact
Rscript scripts/115_clade_aware_breakpoint_tests.R strain_pair_bp
Rscript scripts/115_clade_aware_breakpoint_tests.R signature_exact
```

Both event definitions are run because Table 5 reports both, and the abstract
quotes the 50-nt class figure.

## Parameters

| Parameter | Value | Why |
|---|---|---|
| Event definitions | `strain_pair_bp` (tol 50), `signature_exact` | the two Table 5 criteria the fold is reported at |
| Mantel method | Spearman | the distances are not expected to be linearly related |
| Mantel permutations | 9,999 | |
| Bootstrap resamples | 10,000 | matches the published cluster bootstrap |
| Seed | 20261222 | one seed for every test here |
| Slice depths | 0.25, 0.40, 0.50, 0.60, 0.75, 0.90 of root-to-tip depth | swept, because the number of blocks, and so the interval's width, depends on the cut |
| Null for the fold | informative-site | the primary null of §2.5; the length null is secondary there |

## Outputs

| File | Contents |
|---|---|
| `results/tables/event_clade_table_<level>.csv` | one row per distinct event: both breakpoint midpoints, how many fall in the SIR, the carrier accessions |
| `results/tables/event_clade_constants_<level>.csv` | p0 under each null, alignment length, observed fold, so the fold is recomputed on a resampled set without reimplementing it |
| `results/tables/clade_aware_breakpoint_tests_<level>.csv` | the Mantel statistics and the block-bootstrap intervals |

Reported in the paper.

## Results

Mantel, against patristic distance between event MRCAs:

| Trait | 50-nt class | exact signature |
|---|---|---|
| Breakpoint position | ρ = 0.204, *P* = 0.0011 | ρ = 0.215, *P* = 0.0001 |
| Breakpoints in the SIR, of an event's two | ρ = −0.063, *P* = 0.90 | ρ = −0.041, *P* = 0.84 |

Clade-block bootstrap, 50-nt class, observed fold 1.90:

| Slice | Blocks | Largest block | 95% CI | Excludes 1 |
|---|---|---|---|---|
| 0.25 | 3 | 41 | 0.00–6.34 | no |
| 0.40 | 5 | 27 | 0.30–2.84 | no |
| 0.50 | 7 | 27 | 0.32–2.70 | no |
| 0.60 | 11 | 12 | 0.82–3.05 | no |
| 0.75 | 17 | 12 | 0.78–3.11 | no |
| 0.90 | 29 | 9 | 1.03–3.17 | yes |
| event, no blocks | 50 | 1 | 1.14–2.79 | yes |

Exact signature, observed fold 2.02: the interval excludes one from the 0.60
slice (12 blocks, 1.01–3.00) onward, and the event-level interval is 1.34–2.69.

## Reading

Breakpoint position carries phylogenetic signal at both definitions, so the
dependence is real. It does not reach the statistic the fold is built from: how
many of an event's two breakpoints fall in the SIR shows a Spearman correlation
near zero and of the wrong sign for clustering. On that evidence the SIR
enrichment is not a restatement of which clade an event sits in.

The clade-block bootstrap cannot settle the question at this sample size. At the
shallowest cuts there are three blocks, one holding 41 of 50 events, and the
interval runs from zero to 6.34. That is the small-number-of-clusters limit of a
block bootstrap, not evidence about the SIR, and this virus's structure imposes
it: MSV-A holds 760 of the 933 genomes, so any cut deep enough to separate the
major strains leaves very few blocks. Where the design has resolution the two
agree.

## Caveats a reviewer would raise

- The MRCA of an event's carriers is an upper bound on where the event sits. If
  a carrier is misassigned by the screen, the MRCA is pulled deeper.
- The slice is a uniform cut in time, so blocks are not of equal size. The
  largest-block column is given for that reason.
- The window scan of §2.5 is untouched. Its envelope relocates breakpoints
  singly and preserves neither the pairing within an event nor the clade
  structure, so it is permissive on both counts. This is stated in §2.5 and in
  the supplementary material.
- The event-level interval recomputed here reproduces Table 5's lower bounds to
  the rounding there, and its upper bounds differ by about 0.1, which is what
  resampling tails do under a different seed. The lower bound is the figure that
  decides whether one is excluded.

## Versions

Python 3.13, numpy; R 4.4.2 under the project's pinned `renv`, with ape 5.8-1,
vegan 2.7-5 and permute 0.9-10 as recorded in `renv.lock`. `renv::status()`
reports a pre-existing inconsistency in `nnet`, `survival` and `phangorn` that
predates this analysis and does not involve ape or vegan.

Written 2026-12-22.
