# Repo-relative paths in scripts 70, 71, 72, 73 and 75 (2026-12-14)

Purpose: replace the cloud default paths (`<cloud work dir>/...` and
`work/uploads/MSV_DURABILITY/...`) with paths relative to the project
root, as was done for script 71b, then rerun each script and confirm its outputs
match the current ones.

## Edits (paths only, plus a create-folder line where the new output folder may not exist)

| script | old | new |
|---|---|---|
| 70 | `/mnt/.../scripts`, `/mnt/.../results/tables/recomb_sim933_truth.csv`, `/mnt/.../results/recombination_full/msv933_3seq_triplets.csv`, out `<cloud work dir>/fig_calib933` | `scripts`, `results/tables/recomb_sim933_truth.csv`, `results/recombination_full/msv933_3seq_triplets.csv`, out `results/tables/fig_calib933` |
| 71 | stem `<cloud work dir>/fig_calib933_signature_exact`, base `<cloud work dir>/fig_calib933` | stem `figures/fig_calib933/fig_calib933_signature_exact`, base `results/tables/fig_calib933` |
| 72 | `/mnt/.../scripts`, `/mnt/.../results/msv_timetree.nex`, out `<cloud work dir>/audit` | `scripts`, `results/msv_timetree.nex`, out `results/simulator_audit` (+ `os.makedirs`) |
| 73 | `/mnt/.../results/msv_timetree.nex`, out `<cloud work dir>/audit/phangorn.csv` | `results/msv_timetree.nex`, out `results/simulator_audit/phangorn.csv` (+ `dir.create`) |
| 75 | stem `<cloud work dir>/fig_calib933_signature_exact` | stem `figures/fig_calib933/fig_calib933_signature_exact` |

## Reruns, from the project root

Python: `~/miniconda3/envs/aim3_pc/bin/python` (`python_versions.txt`: Python 3.11.18,
numpy 2.4.6, scipy 1.17.1). R: project renv, R 4.4.2, ggplot2 3.5.2, with
`renv/library-audit` appended to the library path.

    python scripts/70_fig_calibration_n933_tables.py
    Rscript scripts/75_fig7_calibration_n933_final.R {signature_exact,bp_bin_50nt} <scratch stem>
    Rscript scripts/71_fig_calibration_n933.R signature_exact <scratch stem>

## Results

- **70: did NOT reproduce exactly.** Two of the four tables differ from the committed
  ones (`rerun70_tables/` holds the rerun's copies; the committed versions were put back):
  - `fig_calib933_real.csv`, signature_exact row: `params` changed from
    `s=0.4924;log_alpha=14.29;log_c=-4.368` to `s=0.4924;log_alpha=14.03;log_c=-4.369`.
    `K_hat` = 108.0 and every other value unchanged; the bp_bin_50nt row unchanged.
  - `fig_calib933_curve.csv`: 1,326 numbers differ, largest relative difference
    5.2e-4; same 439 rows.
  - Recorded difference: log_alpha 14.29 (committed) against 14.03 (rerun); the
    corrected count K_hat = 108.0 is unchanged. Cause (checked 2026-12-14,
    scripts/100_profile_log_alpha.py, results/logs/profile_log_alpha_20261214/):
    the fit objective is flat in log_alpha. Profiled from 8 to 20 with s and log_c
    refitted, the Poisson negative log likelihood stays within 0.012 units (from
    0.0039 below to 0.0077 above the free fit), against 1.92 for a 95% profile
    interval, and the corrected count stays 107.99 to 108.01. The two optima differ
    in objective by 5.8e-5. log_alpha is therefore not identified above 8 and is not
    reported to more than its order of magnitude.
- **75:** both criteria pixel-identical to `figures/final_v3/fig7_calibration_n933_*_final.png`.
- **71:** PNG pixel-identical to `figures/fig_calib933/fig_calib933_signature_exact.png`.
  Its PDF was not written: `cairo_pdf` needs XQuartz, absent on the Mac
  ("unable to load shared object .../grDevices/libs//cairo.so").
- 75 and 71 ran while script 70's rerun tables were in place, so those table
  differences do not change the figures at 400 dpi.
- **72 and 73: not run.** Work stopped at the script 70 difference, as instructed.

In these logs the temporary output folder is written as `<scratch>` and the old
cloud output folder as `<cloud work dir>`.

Status (decision 2026-12-14, option 1): the path fixes for scripts 70, 71, 72, 73
and 75 are committed; the committed tables are kept unchanged; the rerun's two tables
stay here in rerun70_tables/ as the record of the difference.
