# Known-truth 3SEQ screens at n = 933: per-child output

Forty coalescent simulations at the real sample size (n = 933 genomes), each
screened with 3SEQ on the GLBRC HTCondor pool. They exist to test the
detection correction of `notes/22` at the real number of flagged children
(m = 933) instead of extrapolating it from m <= 300. The analysis that uses
them is `scripts/68_sim933_detection_correction.py`, written up in
`notes/26_sim933_detection_correction.md`.

## Contents

| path | what it is |
|---|---|
| `screens/<tag>/<tag>.3s.rec.csv` | 3SEQ per-child output: one best-supported triplet per flagged child (checked: rows = unique `C_ACCNUM` in every file) |
| `screens/<tag>/<tag>.3s.log` | 3SEQ run log; every one ends in "Log saved" |
| `truth/<tag>.truth.json` | the simulation's truth record: seed, true recombination events, true topology changes, divergence, segregating sites |
| `tags.txt` | the 40 tags in submission order |

Two replicates (`r1e-07_2`, `r1e-07_7`, one true topology change each) have
no `.rec.csv`. That is not a failure: 3SEQ writes rows only for recombinant
children, and both logs end normally.

Tags read `s_d1_n933_r<rho>_<replicate>`: one panmictic deme, n = 933, eight
replicates at each rho = 1e-7, 5e-7, 2e-6, 8e-6, 3e-5 per site per
generation.

## Provenance

* **Simulation.** `scripts/22_sim_recomb_truth.py --emit-only` (msprime 1.4.5,
  tskit 1.0.4; Ne = 1000, mu = 3.6e-5, 2,778 sites, ploidy 1, JC69, base
  seed 20261205 stepped by 7 per replicate). The truth records were written
  to a session scratch folder in an earlier session and copied here on
  2026-12-08. They were never on the cluster.
* **Screen.** 3SEQ 1.8 (bioconda `3seq-1.8-h9948957_6`, `~/msv_recomb/env` on GLBRC; the real screen used the same release, osx build `3seq-1.8-h5fa12a8_6`, and the same p-value table), `-full`,
  p-value table `PVT.3SEQ.2017.700`, one single-core job per replicate,
  AVX2 nodes only (`cluster/recomb/recomb.sub`, `run_3seq.sh`). Note that
  `results/tables/recomb_sim933_manifest.json` records the local
  `geneconv3seq` binary path in its `threeseq` field: that field is the
  ingest step's default argument, not the binary that ran these screens.
* **Copied from** `<submit-host>:~/msv_sim933/` on 2026-12-08 (rsync of `*.3s.rec.csv`
  and `*.3s.log` only). `notes/22` described 39 screens in
  `~/msv_sim933_complete_snapshot`; the 40th (`r8e-06_1`) finished after that
  snapshot and is in the live folder. For the other 39 the `.rec.csv` in the
  live folder and the snapshot are identical (md5).

## Checks run before use

1. **Truth matches screen.** The FASTA written next to each truth record and
   the FASTA the cluster screened have the same md5 for all 40 replicates.
2. **Truth reproduces from seed.** `s_d1_n933_r5e-07_0` re-simulated from its
   recorded seed gives 18 recombination events, 14 topology changes and 930
   segregating sites, the same as its truth record.
3. **Completeness.** All 40 logs contain "Log saved"; no replicate needed
   Hogan-Siegmund approximated p-values (`pvals_approximated` = 0 throughout).
4. **The collapsing code reproduces the real screen.** Running the same
   signature definitions on `results/recombination_full/msv933_3seq_triplets.csv`
   gives 933 rows (933 unique children). Under the simulation's own definitions (`scripts/22` group(), breakpoints only) it gives 65 exact and 43 binned; with the parent-strain-pair
   definition of `scripts/17`, the 66 exact signatures and 50 binned events
   reported in `notes/22`.

## Collapsed table

`scripts/22_sim_recomb_truth.py --ingest` (slim_env Python, msprime 1.4.5)
collapsed the 40 screens into `results/tables/recomb_sim933_truth.csv`
(written to scratch first, then copied in; nothing existing was overwritten):

    ~/miniconda3/envs/slim_env/bin/python scripts/22_sim_recomb_truth.py \
        --ingest <dir with truth.json + one folder per screen> \
        --sizes 933 --rho 1e-7,5e-7,2e-6,8e-6,3e-5 --replicates 8 \
        --out-prefix results/tables/recomb_sim933

## Result

Used in `notes/26_sim933_detection_correction.md`: the real screen's 65
exact signatures at m = 933 imply 108 true topology-changing events (95%
calibration interval 81-141).
