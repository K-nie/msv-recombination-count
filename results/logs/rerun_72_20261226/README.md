# Rerun of script 72, closing the open item of 2026-12-14 (2026-12-26)

Question: the rerun of 2026-12-14 (`results/logs/rerun_72_73_20261214/README.md`)
left script 72 unrun and marked it **Open**, recording that "no environment used
for this project has numpy, scipy and dendropy together". Does an environment
now have all three, and does script 72 reproduce its stored table?

Both answers are yes.

- **Environment.** `~/miniconda3/envs/msv_py` carries Python 3.11.18, dendropy
  5.1.3, numpy 2.4.6 and scipy 1.17.1 together. The 2026-12-14 attempt used
  `aim3_pc`, which has no dendropy, which is the only reason it failed. Nothing
  was installed for this rerun.

- **Command, from the project root.**

      ~/miniconda3/envs/msv_py/bin/python scripts/72_simulator_audit.py 20

  Exit 0 in 5.2 s wall (24.2 s user, 4.7 s sys). Log in `72.log`, with the
  project folder written as `<project>`.

- **Result.** `results/simulator_audit/ours.csv` is byte-identical to the stored
  `results/tables/simulator_audit_scripts34.csv` and to the file as committed,
  md5 `7d7602ae549428e0780bf468e0558248` for all three. `git status results/`
  reports no change. The seed is fixed at 20261208 inside the script and the
  replicate count is the sole argument, so the run is deterministic. Reproduced.

## What this does and does not settle

It settles the scripts/34 side of the simulator audit. The twenty replicates
behind `simulator_audit_scripts34.csv` regenerate exactly from the deposited
script.

It does not re-make the comparison against phangorn. Script 72 writes only the
project simulator's replicates. The phangorn side comes from script 73, whose
twenty-replicate run was made under phangorn 2.11.1 and is stored as
`results/tables/simulator_audit_phangorn.csv`. What the 2026-12-14 rerun
reproduced under phangorn 2.12.1 is the five-replicate reference run stored as
`results/tables/audit_phangorn_mac.csv`, byte-identical, not the twenty-replicate
comparison.

## The comparison as it stands

Welch two-sample tests on the two deposited twenty-replicate tables, scipy
1.17.1:

| quantity | scripts/34 | phangorn | difference | *t* | *P* |
|---|---|---|---|---|---|
| mean pairwise *p* | 0.084033 | 0.084112 | −0.09% | −0.084 | 0.934 |
| sd of *p* | 0.081546 | 0.082000 | −0.55% | −0.484 | 0.631 |
| 95th percentile of *p* | 0.230040 | 0.232450 | −1.04% | −0.821 | 0.417 |
| segregating sites | 895.8 | 895.45 | +0.04% | 0.121 | 0.905 |
| modules at the 94% cut | 22.00 | 22.25 | −1.12% | −0.925 | 0.361 |

Every quantity agrees within 1.12%, the largest |*t*| is 0.925, and no quantity
separates at *P* < 0.36.

## Caveat for the supplement

The supplementary text says the comparison was "reproduced under phangorn
2.12.1". On the record above that is not what happened. The phangorn reference
run was reproduced at five replicates under 2.12.1. The twenty-replicate
comparison was not re-made, and the 2.11.1 attribution of the deposited table is
correct. The sentence needs to separate the two.
