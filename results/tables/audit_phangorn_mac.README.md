# phangorn reference run for the simulator audit (Mac, 2026-12-08)

`audit_phangorn_mac.csv`: five replicates of the Jukes-Cantor + discrete-gamma (alpha 1.0, 8 categories)
process simulated by `phangorn::simSeq` down `results/msv_timetree.nex` (933 tips), L = 1057, mu = 1.26e-4
per site per year, seed 20261208. This is the reference implementation that `scripts/72_simulator_audit.py`
compares against the project simulator (scripts/34).

- Command, from the project root: `Rscript scripts/73b_phangorn_reference_mac.R` (default 5 replicates; 15 s).
- Script 73b is script 73 with a `.libPaths()` line prepending `renv/library-audit` and local input/output
  paths in place of the cloud run's own paths.
- Versions: phangorn 2.12.1, ape 5.8.1, R 4.4.2. phangorn and the imports the renv session cannot see
  (ape 5.8-1, fastmatch 1.1-8, quadprog 1.5-8, igraph 2.3.3, Matrix 1.7-5, lattice 0.22-9) were installed
  as CRAN macOS binaries into `renv/library-audit` with renv not loaded (`Rscript --vanilla`). The pinned
  renv library and `renv.lock` were not changed (lockfile md5 a93ff69c55a649437a9d78b456a93f6c before and after).
- Output per replicate: mean_p 0.0800-0.0883, sd_p 0.0777-0.0862, p95_p 0.226-0.246, segregating sites
  886-903, modules at 94 % identity (complete linkage) 21-23.
