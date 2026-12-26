#!/usr/bin/env python3
"""
Finding A3: recompute the n = 933 calibration interval with the dispersion
floored at 1 and with count-based predictive draws.

The published interval (scripts/68) builds its predictive distribution as
mu + Normal(0, sqrt(phi*mu)), with phi the Pearson dispersion fitted on the
same 40 replicates. At n = 933 that phi is 0.85, i.e. below 1, so it makes the
interval NARROWER than Poisson, and the draws are continuous where the quantity
is a count. This recomputes the same interval three ways, changing nothing else:

  published      Gaussian draws, phi as fitted            (reproduces scripts/68)
  floored        Gaussian draws, phi = max(phi, 1)
  count_floored  negative-binomial draws with mean mu and variance phi*mu,
                 phi = max(phi, 1); Poisson when phi == 1

Everything else — the bootstrap parameter sets, the grid, the inversion rule,
the seed — is the published procedure, imported from scripts/27 and mirrored
from scripts/68 so the comparison isolates the one change.

    python scripts/107_calib_interval_floor.py
"""
import csv, importlib.util
from pathlib import Path
import numpy as np

spec = importlib.util.spec_from_file_location("s27", Path("scripts/27_detection_correction.py"))
s27 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s27)
mu_f, p0, pn = s27.MODELS["dirichlet_fp"]

CRIT = "signature_exact"
D_OBS, M_OBS = 65.0, 933.0
BOOTS, DRAWS, SEED = 300, 400, 20261210

big = s27.load_sim("results/tables/recomb_sim933_truth.csv")
K = np.array([r["K"] for r in big]); m = np.array([r["m"] for r in big])
D = np.array([r[CRIT] for r in big])
keep = K > 0
K, m, D = K[keep], m[keep], D[keep]

p_hat = s27.fit(mu_f, p0, K, m, D).x
reg = K >= 20
mu_reg = np.maximum(mu_f(K[reg], m[reg], p_hat), 1e-9)
phi = float(np.sum((D[reg] - mu_reg) ** 2 / mu_reg) / (reg.sum() - len(p_hat)))
k_hat = s27.invert(D_OBS, M_OBS, mu_f, p_hat)

rng = np.random.default_rng(SEED)
boots = []
n = len(K)
for _ in range(BOOTS):
    i = rng.integers(0, n, n)
    boots.append(s27.fit(mu_f, p0, K[i], m[i], D[i], quick=True).x)

grid = np.arange(max(1.0, 0.3 * k_hat), 3.0 * k_hat, 0.5)

def interval(mode, phi_used):
    r = np.random.default_rng(SEED)
    inside = []
    for Kv in grid:
        mus = np.maximum(np.array([mu_f(np.array([Kv]), np.array([M_OBS]), pb)[0] for pb in boots]), 1e-9)
        if mode == "gauss":
            sims = (mus[:, None] + r.standard_normal((len(mus), DRAWS)) * np.sqrt(phi_used * mus)[:, None]).ravel()
        else:
            if phi_used <= 1.0 + 1e-12:
                sims = r.poisson(np.repeat(mus[:, None], DRAWS, axis=1)).ravel().astype(float)
            else:                      # negative binomial with variance phi*mu
                p = 1.0 / phi_used
                nb_n = mus * p / (1 - p)
                sims = r.negative_binomial(np.repeat(nb_n[:, None], DRAWS, axis=1), p).ravel().astype(float)
        lo, hi = np.quantile(sims, [0.025, 0.975])
        inside.append(lo <= D_OBS <= hi)
    inside = np.array(inside)
    ks = grid[inside]
    return (float(ks.min()), float(ks.max())) if inside.any() else (float("nan"),) * 2

rows = []
for label, mode, phi_used in (("published (Gaussian, phi as fitted)", "gauss", phi),
                              ("floored (Gaussian, phi >= 1)", "gauss", max(phi, 1.0)),
                              ("count-based (NB/Poisson, phi >= 1)", "count", max(phi, 1.0))):
    lo, hi = interval(mode, phi_used)
    rows.append({"variant": label, "phi_used": round(phi_used, 3), "K_hat": round(k_hat, 1),
                 "lo": round(lo, 1), "hi": round(hi, 1), "width": round(hi - lo, 1),
                 "grid_edge_touched": bool(lo <= grid[0] + 1e-9 or hi >= grid[-1] - 1e-9)})
    print(rows[-1])

with open("results/tables/calib_interval_dispersion_floor.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("fitted phi at n = 933:", round(phi, 3))
print("wrote results/tables/calib_interval_dispersion_floor.csv")
