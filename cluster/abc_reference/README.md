# ABC reference run: 300 known-truth screens with drawn parameters

Purpose and priors: `notes/30_validity_and_design.md` section 5 and the header
of `scripts/90_abc_reference_sim.py`. Submitted 2026-12-12 as an HTCondor DAG
(DAGMan 155176; simulation job 155177) from the access point, working directory
`~/abc_reference`. Everything runs on execute nodes. The Mac only submits and
collects.

## Steps

1. `simulate` (simulate.sub, one core, 4 GB): runs `90_abc_reference_sim.py
   --accept 300 --emit fasta --seed 20261212` and keeps 300 draws that pass the
   acceptance rule. It returns `fasta/` (alignments plus truth JSONs),
   `tags.txt` and `draws_log.json`, which records every draw including the
   rejected ones. The local pilot kept 42% of draws at about 3 s each, so this
   step needs roughly 40 min.
2. `screen` (recomb.sub, 300 jobs, one core and 3 GB each, AVX2 nodes):
   3SEQ 1.8 from `~/msv_recomb/env` through the fixed wrapper `run_3seq.sh`
   (md5 fd25edcb05ed83e066d774293dbcb423). The sweep's per-screen time was
   2.4-4.6 h (median 3.1 h), so this step is about 930 core-hours.

The scripts here are copies of `scripts/22`, `scripts/86` and `scripts/90` at
submission. The simulation environment is `~/abc_reference/env`: conda-forge
Python 3.12, msprime 1.4.5, tskit 1.0.4 and numpy 2.5.5, the same msprime and
tskit as slim_env on the Mac. That env was built on the access point itself
before the rule against running anything there was stated. Future builds go
through a Condor job.

## Collect and score (light, on the Mac)

Copy `~/abc_reference/abc_*` (screen output) and `~/abc_reference/fasta/*.truth.json`
into `results/abc_reference/`, then extend `scripts/91_abc_reference_table.py`
to read them. Add the reference rows and rerun `scripts/92_abc_event_count.R`.
A screen is complete when its `.3s.log` says "Log saved".
