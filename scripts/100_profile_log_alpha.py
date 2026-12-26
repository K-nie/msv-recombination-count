#!/usr/bin/env python3
"""
Is the n = 933 calibration fit flat in log_alpha?

Script 70 refitted on 2026-12-14 gave log_alpha 14.03 where the committed table
has 14.29 (signature_exact criterion), with the same corrected count, 108.0.
This script evaluates the fit objective of script 70 (Poisson negative log
likelihood of equation 2 plus the spurious term, scripts/27 `nll`) at both
reported optima, then profiles it over log_alpha from 8 to 20 in steps of 0.25,
refitting s and log_c at each value with the same Nelder-Mead settings and
jitter starts as scripts/27 `fit`. At every point it inverts the fitted curve
at the real screen (D = 65 signatures, m = 933) as script 70 does.

Reads the same inputs as script 70. Writes one new table only:
    results/tables/script70_log_alpha_profile.csv

    python scripts/100_profile_log_alpha.py
"""
import csv, importlib.util
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

HERE = Path("scripts")
def _load(n, f):
    sp = importlib.util.spec_from_file_location(n, HERE / f)
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
s27 = _load("s27", "27_detection_correction.py")
s68 = _load("s68", "68_sim933_detection_correction.py")

big = s27.load_sim("results/tables/recomb_sim933_truth.csv")
real, _ = s68.group_real("results/recombination_full/msv933_3seq_triplets.csv")
mu_f, p0, pn = s27.MODELS["dirichlet_fp"]
crit = "signature_exact"
K = np.array([r["K"] for r in big]); m = np.array([r["m"] for r in big]); D = np.array([r[crit] for r in big])
keep = K > 0; K, m, D = K[keep], m[keep], D[keep]
D_obs = float(real[crit])

def nll(p):
    return s27.nll(np.asarray(p, float), mu_f, K, m, D)

def refit_at(la):
    """Minimise over (s, log_c) with log_alpha fixed, jitter starts as in scripts/27 fit."""
    best = None
    for jitter in [0.0, 0.3, -0.3, 1.0]:
        start = [p0[0] + jitter * abs(p0[0]), p0[2] + jitter * abs(p0[2])]
        r = minimize(lambda q: nll([q[0], la, q[1]]), start, method="Nelder-Mead",
                     options={"maxiter": 20000, "xatol": 1e-8, "fatol": 1e-10})
        if best is None or r.fun < best.fun:
            best = r
    return best

full = s27.fit(mu_f, p0, K, m, D)
print("free fit now: s=%.6g log_alpha=%.6g log_c=%.6g  nll=%.10f  K_hat=%.4f"
      % (*full.x, full.fun, s27.invert(D_obs, 933.0, mu_f, full.x)))

# the two reported optima, as printed in the tables (4 significant figures)
for lab, p in [("committed table", [0.4924, 14.29, -4.368]), ("rerun 2026-12-14", [0.4924, 14.03, -4.369])]:
    print("%-17s nll=%.10f  K_hat=%.4f" % (lab, nll(p), s27.invert(D_obs, 933.0, mu_f, p)))

rows = []
for la in np.arange(8.0, 20.0 + 1e-9, 0.25):
    r = refit_at(la)
    p = [r.x[0], la, r.x[1]]
    rows.append({"log_alpha": round(float(la), 2), "s": r.x[0], "log_c": r.x[1], "nll": r.fun,
                 "nll_minus_free_fit": r.fun - full.fun,
                 "K_hat": s27.invert(D_obs, 933.0, mu_f, p)})
with open("results/tables/script70_log_alpha_profile.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows:
    print("log_alpha %5.2f  s %.5f  log_c %.5f  nll-free %+.3e  K_hat %.3f"
          % (r["log_alpha"], r["s"], r["log_c"], r["nll_minus_free_fit"], r["K_hat"]))
print("wrote results/tables/script70_log_alpha_profile.csv")
