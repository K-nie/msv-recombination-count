# Is the n = 933 calibration fit flat in log_alpha? (2026-12-14)

Question: script 70's rerun gave log_alpha 14.03 where the committed table has
14.29 (signature_exact), with the same corrected count, 108.0. Is that an
optimiser landing on a flat surface?

Command (project root): `~/miniconda3/envs/aim3_pc/bin/python scripts/100_profile_log_alpha.py`
(Python 3.11.18, numpy 2.4.6, scipy 1.17.1). Inputs as script 70:
`results/tables/recomb_sim933_truth.csv` (n = 933 replicates with K > 0) and
`results/recombination_full/msv933_3seq_triplets.csv` (D = 65, m = 933).
Objective: scripts/27 `nll` (Poisson, up to log D!) for model dirichlet_fp.
Profile: log_alpha 8 to 20 in steps of 0.25 (49 points), s and log_c refitted by
Nelder-Mead (maxiter 20000, xatol 1e-8, fatol 1e-10, the four jitter starts of
scripts/27 `fit`). Output: `results/tables/script70_log_alpha_profile.csv`
(log_alpha, s, log_c, nll, nll_minus_free_fit, K_hat). No existing table changed.

Results (`100.log`):
- Free fit today: s 0.492443, log_alpha 14.0263, log_c -4.36852, K_hat 108.008.
- Objective at the committed optimum (0.4924, 14.29, -4.368): -15188.4558576;
  at the rerun optimum (0.4924, 14.03, -4.369): -15188.4559153; difference 5.8e-5.
- Along the profile the objective stays within 0.012 units (0.0039 below to 0.0077
  above the free fit; 1.92 is the rise that bounds a 95% profile interval). Points
  below the free fit show the optimiser stopping on a flat ridge.
- K_hat along the profile: 107.99 to 108.01.

Reading: log_alpha is not identified above 8; the data fit the large-alpha limit
(equal chance of detection for every event). The two runs differ only in where the
optimiser stopped on that ridge. Report log_alpha only as "large (above about 8)",
never to more digits. Along the profile s runs 0.49242 to 0.49260 (so 0.492 to three
significant figures) and log_c -4.36908 to -4.36860 (-4.369 to four); quote s to three
significant figures and log_c to four at most.
