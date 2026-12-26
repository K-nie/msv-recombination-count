# Per-n calibration for the sample-size design rule

Purpose: `notes/30_validity_and_design.md` section 7. The first rule (scripts/85)
failed because one detection model fitted across n was biased by n. This run
gives a reference table at n = 100, 200 and 400 under the same prior model as
the ABC reference run (scripts/90), to pair with the existing n = 933 screens.

## Steps (HTCondor on GLBRC, working directory `~/design_rule`)

1. `simulate` (simulate.sub, `draws=100`, one core, 4 GB): `98_design_subsample_sim.py`
   re-simulates the first 100 accepted reference draws from their recorded
   seeds, stops if any history differs from its stored truth, then writes
   nested uniform subsets of 400, 200 and 100 genomes (subset seed 20261213 +
   draw). Output: `fasta_n/` (300 alignments and truth JSONs) and `tags.txt`.
2. `screen` (recomb.sub, 300 jobs, one core and 2 GB, AVX2 nodes): 3SEQ 1.8
   through `run_3seq.sh` (md5 fd25edcb05ed83e066d774293dbcb423).

## Test jobs, 2026-12-12 (`~/design_rule_test`)

* Condor 155276, `draws=2`: exit 0, 32 s wall. Both histories reproduced their
  stored truth on the cluster env (K 185 and 48). On the Mac (arm64, slim_env)
  the same seed gave K 188 for abc_0003, so simulation must stay on the
  cluster's x86_64 env; `--allow-mismatch` exists only for local code tests.
* Condor 155277, one 3SEQ screen of abc_0003_n400: exit 0, 1,068 s wall,
  0 approximated p-values, "Log saved".

Cost estimate: 100 x (about 0.3 h at n = 400 plus less at 200 and 100), so
about 30-40 core-hours plus a 30-min simulate job.

The python scripts here are copies of scripts/22, 86, 90 and 98 at submission.
