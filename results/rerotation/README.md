# Are the breakpoint hotspots artefacts of the rotation origin?

## The question

Circular genomes have to be cut somewhere before they can be aligned, and the
alignment is least trustworthy where they were cut and rejoined. Both hotspots
this paper reports sit near that cut: the short intergenic region is its
neighbour, and the second run covers the origin-containing part of the LIR.
A hotspot at the junction is exactly what a rotation artefact would look like,
so the claim is not safe until the junction is moved and the hotspots stay put.

## The design

Every genome was rotated to a second origin so that **canonical column 2001
became position 1**. That lands the junction in mid-*Rep*, about 600 columns
from the SIR run and about 1,700 from the second run, which is as far from both
as a 2,778-column circle allows.

The rotation is applied to each ungapped genome, by a count taken from that
genome's own row, and the rotated set is then re-aligned from scratch. Nothing
else changes: same MAFFT version and settings, same 3SEQ binary and p-value
table, same chunking, same downstream scripts.

## Running it

```bash
# 1. rotate and re-align (MAFFT v7.526, --auto, as in 2.1)
mafft --auto --quiet msv933_rot2000.fasta > msv933_rot2000.aln.fasta

# 2. screen on HTCondor: 12 chunks, every parent available to every chunk,
#    children split 78/78/.../75.  3SEQ 1.8.0 build 210224, PVT.3SEQ.2017.700
condor_submit rerot.sub

# 3. carry the breakpoints back into canonical columns
python3 scripts/116_rerotation_control.py \
    --rotated <dir>/msv933_rot2000.aln.fasta \
    --chunks  <dir>/chunks \
    --out     results/rerotation

# 4. the published enrichment code, unmodified, on the mapped breakpoints
python3 scripts/26_sir_enrichment.py \
    --full results/rerotation/msv933_rerot_triplets_mapped.csv \
    --subset results/recombination_3seq_triplets.csv \
    --out results/rerotation/sir_enrichment_rerot_26.csv \
    --alignment data/processed/msv_935.aln.fasta

# 5. the published window scan, unmodified, run against a shadow project root
#    holding the mapped triplets in place of the canonical ones
Rscript scripts/63_fig5_breakpoints_v3.R <shadow_root> signature_exact
```

Steps 4 and 5 run the published scripts rather than re-implementing them, so
what is being compared is the data and not two pieces of code.

## The column map

`scripts/116_rerotation_control.py` does not assume the two alignments are a
clean circular shift of each other. MAFFT is free to place gaps differently on
a re-rotated input, so the map is taken per sequence and then by majority.

| | |
|---|---|
| columns in the rotated alignment | 2,778 |
| columns that map | 2,778 |
| columns below 95% agreement | 31 |
| rotated column 1 maps to | canonical 2001 |
| descents along the map | 13 (a clean circular shift gives 1) |

The re-aligned set came out at 2,778 columns, the same width as the canonical
alignment.

## Results

Both screens flag all 933 sequences and return 1,866 triplet-level breakpoints.

### SIR enrichment, informative-site null, midpoint placement

| unit | canonical events | fold | re-rotated events | fold |
|---|---|---|---|---|
| triplet | 933 | 2.581 | 933 | 2.609 |
| strain pair | 17 | 1.864 | 19 | 2.002 |
| strain pair + breakpoint | 50 | **1.901** | 53 | **2.033** |
| exact signature | 66 | 2.017 | 73 | 2.171 |

The manuscript's headline 1.90-fold becomes 2.03. Every fold is slightly higher
after re-rotation, none lower.

### Window scan, 200 nt, 1,000 permutations, global 99% threshold

Runs are given as spans of window starts, which is what the script writes.

| | canonical | re-rotated |
|---|---|---|
| second run | starts 7–206, peak 33 at centre 246 | starts 11–78 and 83–206, peak 33 at centre **247** |
| SIR run | starts 1031–1259, peak 39 at centre 1315 | starts 1031–1260, peak 44 at centre **1315**, plus 1265–1268 and 1275–1323 |
| anything near column 2001 | — | **none** |

Both hotspots sit where they did. The second run ends at the same column (206)
and peaks one column away. The SIR run starts at the same column (1031) and
peaks at the same centre, with a higher count. Moving the junction roughly 2,000
columns produced no hotspot at the new junction.

## How to read it

Neither hotspot is an artefact of where the genomes were cut. The folds move
slightly upward rather than downward, so the published figures are if anything
conservative.

One thing does move, and it is worth saying rather than burying: the **event
counts rise**, 66 exact signatures to 73 and 50 strain-pair-plus-breakpoint
classes to 53, while the triplet-level count is unchanged at 1,866. Re-alignment
shifts some breakpoint intervals by a column or two, which splits signature
classes that the canonical alignment merged. That is a direct measurement of
how sensitive the signature-exact criterion is to alignment at the column
level, and it supports the manuscript's own position that the counting
convention, not the screen, is what the headline number rests on.

## Versions and provenance

- MAFFT v7.526 (2024/Apr/26), `--auto`, 4 threads
- 3SEQ 1.8.0 build 210224 from `~/msv_recomb/env`, p-value table
  `PVT.3SEQ.2017.700`, md5 checked in every job log
- HTCondor, 12 jobs, 1 core and 2 GB each, AVX2 nodes required; chunk runtimes
  1,078 to 1,445 s
- Python 3.11 for scripts 116 and 26; R 4.4.2 with ggplot2 3.5.2, gggenes
  0.7.0, patchwork 1.3.2 for script 63, project renv
- Canonical comparators: `results/tables/sir_enrichment.csv` and
  `results/tables/fig5R3_breakpoints_signature_exact_hotspots.csv`

## Caveats

- The rotation moves the junction but cannot remove it. This shows the hotspots
  do not follow the junction; it does not show the alignment is free of
  junction effects everywhere.
- The re-rotated window scan splits each run into more pieces than the
  canonical one, because several windows sit within one or two counts of the
  threshold. The run boundaries are therefore not worth comparing at
  single-window resolution; the peaks and the spans are.
- The second run's windows span the LIR and the 5′ movement protein, and its
  peak at centre 246 lies inside the movement protein. Under a length null that
  region is breakpoint-poor; the enrichment is against the informative-site
  null, which is the comparison the manuscript uses and the one that matters,
  since 3SEQ can only place a breakpoint where there are informative sites.
- One chunk was first submitted with `-b 0` rather than `-b0`. 3SEQ prints a
  usage error and exits 0, so Condor recorded twelve successful jobs that had
  produced nothing. The job script now refuses to report success unless its
  output file exists.
