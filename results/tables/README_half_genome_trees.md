# Do the two module halves share a genealogy?

## The question

§2.6 defines its null as "with no exchange both genome halves descend through
one genealogy", and equation (4) says what *N* and Δ would be in that case.
Departures from (4) are what the module result reads as exchange. A shared
genealogy is therefore the hypothesis under test, not an assumption the method
needs, so testing it directly gives an independent check on the same
conclusion by a route the module counts never touch.

Separately, the capsid-side and replication-side labels are both scored with
Sankoff parsimony on one dated tree. If the halves carry genealogies that
differ, the minimum-change counts are still well defined on that tree, but a
reader is owed the fact that the tree is a single backbone for two histories.

## What was already on disk

The comparison had been run before this analysis and was never reported:

| file | what it is |
|---|---|
| `results/full_cp_alrt.treefile` | 933-tip ML tree, capsid side, SH-aLRT labels |
| `results/full_rep_alrt.treefile` | 933-tip ML tree, replication side, SH-aLRT labels |
| `results/au_test_full_capsid.iqtree` | AU test of both topologies on the capsid alignment (1,227 sites) |
| `results/au_test_full_rep.iqtree` | AU test of both topologies on the replication alignment (1,375 sites) |

None of these four has a build script in `scripts/`, and the site counts
(1,227 and 1,375) are not the module halves of §2.6 (1,057 and 1,181), so the
partition they used is close to but not the same as the one the module
analysis uses. The 1,375 is 1404–2778, which carries the LIR.

## What this analysis does

`scripts/117_half_genome_trees.R` compares two half-genome trees. It does not
rest on a raw Robinson-Foulds count: on 933 tips most branches are short and
weakly supported, two trees from independent data disagree on nearly all of
them whatever the truth is, and an RF distance near its maximum says little.
It counts instead the branches that one tree resolves at SH-aLRT ≥ 80 and the
other contradicts at SH-aLRT ≥ 80, which noise cannot explain.

```bash
Rscript scripts/117_half_genome_trees.R \
    results/full_cp_alrt.treefile \
    results/full_rep_alrt.treefile \
    results/tables
```

A second run on trees built from the exact module halves (173–1229 and
1404–2584, under IQ-TREE 3.1.4, GTR+G, SH-aLRT 1000, on HTCondor) tests the
same thing on the partition §2.6 actually uses.

## Results

From the pre-existing trees:

| quantity | value |
|---|---|
| internal branches per tree | 932 |
| branches present in both | 148 |
| branches at SH-aLRT ≥ 80, capsid | 246 |
| branches at SH-aLRT ≥ 80, replication | 321 |
| supported branches shared | 76 |
| supported branches in conflict | 374 |
| Robinson-Foulds (PH85) | 1,568 |
| RF as a fraction of its maximum | 0.843 |

AU test, read from the two `.iqtree` files:

| alignment | best tree | *P*~AU~ against the other tree |
|---|---|---|
| capsid, 1,227 sites | capsid | 1.63 × 10⁻⁴⁹ |
| replication, 1,375 sites | replication | 3.74 × 10⁻²⁹ |

Each half rejects the other half's topology. The named strains behave
differently by depth: MSV-A, C, E, G, I and J are monophyletic in both halves,
F on the capsid side only, K on the replication side only, B in neither. The
deep structure is shared and the fine structure is not, which is what
pervasive exchange looks like.

## The re-run on the exact module halves

The trees above use a replication half that carries the LIR, so the comparison
was repeated on the partition §2.6 actually clusters, 173–1229 and 1404–2584,
with each half given its own unconstrained ML search. Trees in
`results/half_trees/`.

| quantity | pre-existing trees | exact module halves |
|---|---|---|
| branches in both trees | 148 | 141 |
| branches at SH-aLRT ≥ 80, capsid | 246 | 236 |
| branches at SH-aLRT ≥ 80, replication | 321 | 314 |
| supported branches shared | 76 | 68 |
| supported branches in conflict | 374 | 368 |
| RF as a fraction of its maximum | 0.843 | 0.851 |

The AU test was repeated on this partition too, each half's alignment judging
both topologies, with 10,000 RELL replicates:

| alignment | sites | best tree | *P*~AU~ against the other |
|---|---|---|---|
| capsid, 173–1229 | 1,057 | capsid | 1.24 × 10⁻¹¹⁶ |
| replication, 1404–2584 | 1,181 | replication | 6.32 × 10⁻⁵⁵ |

Both are further from the boundary than the pre-existing pair, which is what
giving each half its own ML search on its own columns should do.

The strain pattern is identical under both partitions: MSV-A, C, E, G, I and J
monophyletic in both halves, F on the capsid side only, K on the replication
side only, B in neither. The conclusion does not depend on where the boundary
between the halves is put.

## How to read it

This supports §3.6 rather than undermining it. The AU test rejects the
one-genealogy null that equation (4) describes, in the same direction as the
module counts and on evidence the module counts do not use. The gap it exposes
is one of reporting: the manuscript states the null but never tests it, and the
test was sitting in `results/`.

MSV-B is not monophyletic in either half, which is consistent with the Figure 2
caption already reporting that clade B carries no SH-aLRT support value.

## Which files the manuscript cites

the paper cites the re-run only: the trees in `results/half_trees/` and the AU
tests beside them, built by the cluster job in this README and compared by
`scripts/117_half_genome_trees.R`. Every number in that note comes from those
files.

The four files from 3 December are therefore superseded and nothing in the
manuscript or supplement refers to them. They used a replication half carrying
the LIR and topologies that were not searched on the columns they were judged
on, and they have no build script. They are kept here only as the earlier run
that first raised the question, and they should not be deposited. The reason to
keep them at all is that they agree: 374 conflicting supported branches against
368, and the same strain pattern.

## Versions and provenance

- R 4.4.2, ape 5.8-1 (`dist.topo`, `prop.part`, `is.monophyletic`), project renv
- The pre-existing trees and AU tests date from 3 December 2026; their build
  command is not recorded, which is why the re-run exists
- Re-run: IQ-TREE 3.1.4 Linux-intel, GTR+G, `-alrt 1000`, seed 20261222,
  HTCondor, 4 cores and 8 GB per tree
- Alignment: `data/processed/msv_935.aln.fasta`, 933 genomes, 2,778 columns

## Caveats

- SH-aLRT measures support for a branch of a fixed tree. It does not say a
  better tree is absent, so "supported conflict" means both trees are confident
  given their own topology, not that either topology is correct.
- The threshold of 80 is the one the Figure 2 caption uses for node points.
  Nothing here turns on it. Shared and conflicting supported branches, by
  threshold: 100 and 608 at ≥ 70, 76 and 374 at ≥ 80, 42 and 149 at ≥ 90, 22
  and 84 at ≥ 95, 9 and 29 at ≥ 99. Conflict outnumbers agreement three- to
  fourfold at every level.
- The pre-existing trees use a replication half that includes the LIR. The
  re-run exists because that is not the partition §2.6 clusters on.

## Does it survive clade relatedness?

The full comparison runs on 933 genomes of which 760 are MSV-A. 277 of the 368
conflicting supported branches sit inside MSV-A alone, which is close to its
81% share of the tips, so the conflict is not concentrated there beyond what
clade size predicts. MSV-A does supply relatively fewer of the shared branches,
37 of 68, than its tip share would give.

Conflicting branches carry less signal than agreeing ones. The median
subtending branch length is 0.00252 substitutions per site against 0.00383
(Wilcoxon *P* = 1.3 × 10⁻⁸), so over 1,057 capsid columns a median conflicting
branch rests on roughly three substitutions. None is zero-length and all
cleared SH-aLRT 80, but that is thin enough to need testing rather than
asserting.

`scripts/118_half_trees_clade_thinned.R` thins the sample so that no two
retained genomes are within THR patristic years of each other on the dated
tree, spreading the retained tips over the tree instead of over the sample.
Each half of each thinned alignment then gets its own ML search and the AU test
is repeated.

| Sample | tips | MSV-A share | *P*~AU~ capsid cols | *P*~AU~ rep cols | conflicting : shared |
|---|---|---|---|---|---|
| full | 933 | 81% | 1.24e-116 | 6.32e-55 | 368 : 68 |
| thinned 100 yr | 178 | 65% | 2.88e-114 | 4.65e-10 | 121 : 10 |
| thinned 150 yr | 70 | 50% | 1.54e-08 | 1.68e-08 | 57 : 11 |

Each half still rejects the other's topology on 70 well-separated genomes, and
the conflicting-to-shared ratio does not fall as crowding is removed. Clade B
stays non-monophyletic in both halves at every sample size.

Reproduce: `Rscript scripts/118_half_trees_clade_thinned.R 150 <dir>` then
an ML search per half under IQ-TREE 3.1.4, GTR+G, SH-aLRT 1000 (run on HTCondor;
the submit file is not in this repository), then
`Rscript scripts/117_half_genome_trees.R <capsid> <rep> <out>`. Seed 20261222
throughout. Trees and AU reports in `results/half_trees/thinned/`.

This is a one-way test. It removes crowding as the explanation. It cannot show
that the remaining conflict is all exchange.
