# Rerun of scripts 72 and 73 after the repo-relative path change (2026-12-14)

Question: do scripts 72 and 73, with repo-relative paths (commit cb216d7), still
reproduce their stored tables?

- **73** (`Rscript scripts/73_phangorn_reference.R`, default 5 replicates, seed
  20261208; project renv R 4.4.2 with `renv/library-audit` appended: phangorn
  2.12.1, ape 5.8.1). Output `results/simulator_audit/phangorn.csv` is
  byte-identical to the stored `results/tables/audit_phangorn_mac.csv`
  (md5 f10fd7903f33e7020a6f3e7e529e1a56 for both). Reproduced.
- **72** (`python scripts/72_simulator_audit.py 20` in `~/miniconda3/envs/aim3_pc`,
  Python 3.11.18, numpy 2.4.6, scipy 1.17.1). Did not run: it imports script 34,
  which imports script 31, which needs `dendropy`, and `aim3_pc` has no dendropy
  (`ModuleNotFoundError: No module named 'dendropy'`, see `72.log`). No environment
  used for this project has numpy, scipy and dendropy together, so the comparison
  with `results/tables/simulator_audit_scripts34.csv` was not made. Nothing was
  installed. Open.

Logs: `72.log`, `73.log` (the project folder is written as `<project>`).
