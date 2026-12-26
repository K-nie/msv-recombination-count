#!/usr/bin/env python3
"""
Recovery of a known number of recombination events by RDP5CL and by the 3SEQ
screen, at n = 933: the log-log fits and the RDP-calibrated inversion quoted in
notes/31 section 5.2-5.3, written out as a table so the numbers have a source.

Input: results/tables/rdp5_vs_3seq_n933.csv (one row per simulated alignment,
40 rows; true_events, rdp_events, seq3_signatures).
Fit: ordinary least squares of log(count) on log(true_events) over the
replicates whose count is above zero (a zero has no logarithm; two replicates
at rho = 1e-7 for each method). Reported: slope, the fraction exp(intercept),
and the residual standard deviation of log count (n - 2 degrees of freedom).
Inversion: the real alignment's RDP count (49 unique events,
results/tables/rdp5_real_alignment.csv) inverted through the RDP fit,
K = exp((log 49 - a) / b). Range: 2,000 case-bootstrap resamples of the
replicates, each refitted, with one screen's scatter added as a normal draw of
sd equal to that resample's residual sd on the log count; 2.5 and 97.5
percentiles. Seed 20261215.

Writes results/tables/rdp_recovery_fit.csv and, per recombination rate, the median
(and range) of reported over true events for each method,
results/tables/rdp_recovery_by_rate.csv.

    python scripts/101_rdp_recovery_fit.py
"""
import csv
import numpy as np

rows = list(csv.DictReader(open("results/tables/rdp5_vs_3seq_n933.csv")))
real = list(csv.DictReader(open("results/tables/rdp5_real_alignment.csv")))[0]
assert len(rows) == 40
D_real = float(real["rdp_events"])
true = np.array([float(r["true_events"]) for r in rows])

def ols(x, y):
    b, a = np.polyfit(x, y, 1)
    res = y - (a + b * x)
    return a, b, float(np.sqrt(np.sum(res ** 2) / (len(x) - 2)))

out = []
for method, col in (("RDP5CL", "rdp_events"), ("3SEQ exact signatures", "seq3_signatures")):
    y = np.array([float(r[col]) for r in rows])
    keep = y > 0
    a, b, sd = ols(np.log(true[keep]), np.log(y[keep]))
    row = {"method": method, "replicates_fitted": int(keep.sum()), "replicates_zero": int((~keep).sum()),
           "slope": round(b, 3), "fraction_exp_intercept": round(float(np.exp(a)), 3),
           "residual_sd_log": round(sd, 3), "inverted_at": "", "K_hat": "", "K_lo95": "", "K_hi95": ""}
    if method == "RDP5CL":
        khat = float(np.exp((np.log(D_real) - a) / b))
        rng = np.random.default_rng(20261215)
        X, Y = np.log(true[keep]), np.log(y[keep]); n = len(X); ks = []
        for _ in range(2000):
            i = rng.integers(0, n, n)
            ab, bb, sdb = ols(X[i], Y[i])
            ks.append(np.exp((np.log(D_real) - ab - rng.normal(0, sdb)) / bb))
        lo, hi = np.percentile(ks, [2.5, 97.5])
        row.update({"inverted_at": D_real, "K_hat": round(khat, 1), "K_lo95": round(float(lo), 1),
                    "K_hi95": round(float(hi), 1)})
    out.append(row)
    print(row)

with open("results/tables/rdp_recovery_fit.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
print("wrote results/tables/rdp_recovery_fit.csv")

by = {}
for r in rows:
    by.setdefault(r["rho_per_site"], []).append(r)
tab = []
for rho in sorted(by, key=float):
    g = by[rho]; tv = [float(r["true_events"]) for r in g]
    row = {"rho_per_site": rho, "replicates": len(g), "true_min": int(min(tv)), "true_max": int(max(tv))}
    for lab, col in (("seq3", "seq3_over_true"), ("rdp", "rdp_over_true"), ("rdp_two_method", "rdp_two_method_over_true")):
        v = [float(r[col]) for r in g]
        row.update({lab + "_median": round(float(np.median(v)), 2), lab + "_min": round(min(v), 2), lab + "_max": round(max(v), 2)})
    tab.append(row)
with open("results/tables/rdp_recovery_by_rate.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(tab[0])); w.writeheader(); w.writerows(tab)
print("wrote results/tables/rdp_recovery_by_rate.csv")
