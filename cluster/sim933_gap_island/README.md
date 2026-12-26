# Twenty n = 933 screens: the calibration gap and the island model

These are the two runs the manuscript's limitations section names, prepared and
ready to submit. Everything the jobs need is here. The sandbox shell used for the analysis has no SSH keys and cannot resolve the
submit hosts. The submission itself has to come from a Terminal window.

From the Mac's Terminal, with the project folder as the working directory:

    tar czf /tmp/sim933.tgz -C cluster sim933_gap_island
    scp /tmp/sim933.tgz <user>@<submit-host>:~/
    ssh <user>@<submit-host> "tar xzf sim933.tgz && cd sim933_gap_island \
        && tar xzf fasta.tar.gz && mkdir -p logs && condor_submit recomb.sub"

When the queue drains, bring the results back:

    scp -r '<user>@<submit-host>:~/sim933_gap_island/s_d*' \
        <project>/results/sim933_gap_island/
    cp cluster/sim933_gap_island/truth/*.truth.json \
        <project>/results/sim933_gap_island/

and fold them in with the same collapsing function the existing replicates
used, which is what makes a cluster result and a laptop result the same
function of the same `rec.csv`:

    python3 scripts/22_sim_recomb_truth.py \
        --ingest results/sim933_gap_island \
        --out-prefix results/tables/recomb_sim933 --append

Then re-run `scripts/68_sim933_detection_correction.py` and
`scripts/69_calibration_sensitivity.py` unchanged.

## What the twenty jobs are

**Eight panmictic screens at ρ = 3.5 and 4 × 10⁻⁶** (`s_d1_*`), four each. This
is the gap tier. No existing n = 933 replicate detected between 49 and 98
signatures, and the real screen detected 65, so the corrected count of 108 is
read across that span. These eight simulations recorded 95, 97, 104, 126 events
at 3.5 × 10⁻⁶ and 117, 118, 121, 146 at 4 × 10⁻⁶, which brackets 108, so their
screens should land where the real one did.

**Twelve screens with population structure** (`s_d10_*`), at ρ = 2, 3.5 and
8 × 10⁻⁶, four each. A symmetric ten-deme island model, sampled in the
proportions of the observed strain clades (760, 66, 38, 31, 12, 7, 5, 4, 2, 2
for A, B, F, the sister lineage, G, E, K, C, I and J), which is what makes the
clade shares of a detected event uneven in the way the real screen's are.

## How the island model was calibrated, and where it does not match

The calibration matters, because an island model with the panmictic settings
produces sequences six times too divergent to compare with the real alignment,
and polymorphic-column counts beyond what 3SEQ's exact P-value table covers.
Per-deme effective size and migration were therefore tuned against the real
933-genome alignment, measured directly from it:

| quantity | real alignment | Ne = 100, m = 5 × 10⁻⁴ |
|---|---|---|
| mean pairwise p-distance, all pairs | 0.0670 | 0.0700 |
| mean p-distance, deme 0 against deme 1 | 0.1082 (MSV-A against MSV-B) | 0.1088 |
| mean p-distance within deme 0 | 0.0256 (within MSV-A) | 0.0530 |
| variable columns (A/C/G/T states, gaps ignored) | 1,806 | 1,107–1,473 |

Overall divergence and between-strain divergence match. The variable-column
count does NOT: this table gave 1,283 for the real alignment until 2026-12-15,
but 1,283 is the maximum of the 40 simulated n = 933 calibration screens. The
real alignment holds 1,806 variable columns on the like-for-like definition
(two or more A/C/G/T states, gaps ignored; 1,921 if gaps count as a state,
1,293 parsimony-informative), against 1,107-1,473 here. Within-deme diversity is twice the real within-MSV-A figure, because a
constant-size island deme does not reproduce the recent expansion of the MSV-A
clade. The consequence is that these replicates understate how concentrated the
real sample is inside one clade, so they are a conservative test of the
direction the structure bias runs.

## Resources

`recomb.sub` is the submit file from `cluster/recomb`, unchanged except for the
input paths. It keeps the AVX2 requirement, because the bioconda build of 3SEQ
dies with SIGILL on this pool's x86_64-v2 nodes, and the 3 GB request, which
covers the 436 MB P-value table. A 933-genome replicate is about 1.3 × 10⁸
triplets, so expect one to three hours per job.
