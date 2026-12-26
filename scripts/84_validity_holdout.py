#!/usr/bin/env python3
"""
Does the n = 933 correction return the true event count on screens it was not
fitted to?  Analysis 1 (domain of validity), part one: the 20 screens that
were already simulated and screened on GLBRC but never folded in.

The primary calibration of notes/26 (equation 2 plus the spurious term, fitted
by Poisson ML to the 40 panmictic n = 933 replicates) is refitted here with
the code of scripts/27 and scripts/68 unchanged, then applied blind to each
held-out replicate: its observed exact-signature count D at its own m is
inverted to K_hat, with the same 95% calibration interval scripts/68 reports
for the real screen. The truth K is then compared with K_hat and the interval.

Held-out sets
  gap     panmictic, rho = 3.5e-6 and 4e-6, 8 replicates. Tests the
          interpolation across the D = 49-98 gap the real D = 65 sits in.
  island  ten-deme island model, per-deme Ne 100, m 5e-4, sampled in the
          observed strain proportions, rho = 2, 3.5, 8e-6, 12 replicates.
          Tests the panmixia assumption.
  loo     reference: each of the 40 panmictic replicates, inverted with a
          fit that leaves it out (point estimate only; the interval reuses the
          full-fit bootstrap, so it is slightly optimistic for this row).

    python3 scripts/84_validity_holdout.py \
        --fit results/tables/recomb_sim933_truth.csv \
        --heldout gap=results/tables/recomb_sim933_gap_truth.csv \
        --heldout island=results/tables/recomb_sim933_island_truth.csv \
        --out results/tables/validity_holdout.csv --boot 300
"""

import argparse
import csv
import importlib.util
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


s27 = _load("s27", "27_detection_correction.py")
s68 = _load("s68", "68_sim933_detection_correction.py")

CRIT = "signature_exact"


def load(path):
    rows = []
    for r in csv.DictReader(open(path)):
        if r["status"] != "ok" or int(r["pvals_approximated"]) != 0:
            continue
        rows.append({"n": int(r["n"]), "rho": float(r["rho_per_site"]),
                     "rep": int(r["replicate"]), "demes": int(r["demes"]),
                     "K": float(r["true_topology_changes"]),
                     "m": float(r["triplets_used"]),
                     "D": float(r["detected_bp_exact"]),
                     "div": float(r["mean_pairwise_divergence"]),
                     "poly": int(r["polymorphic_columns"])})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit", required=True)
    ap.add_argument("--heldout", action="append", required=True,
                    help="label=path, repeatable")
    ap.add_argument("--boot", type=int, default=300)
    ap.add_argument("--seed", type=int, default=20261210)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    mu_f, p0, pn = s27.MODELS["dirichlet_fp"]
    fit_rows = load(a.fit)
    K = np.array([r["K"] for r in fit_rows])
    m = np.array([r["m"] for r in fit_rows])
    D = np.array([r["D"] for r in fit_rows])
    keep = K > 0
    K, m, D = K[keep], m[keep], D[keep]
    fit_rows = [r for r, k in zip(fit_rows, keep) if k]
    p = s27.fit(mu_f, p0, K, m, D).x
    reg = K >= 20
    mu_reg = np.maximum(mu_f(K[reg], m[reg], p), 1e-9)
    phi = float(np.sum((D[reg] - mu_reg) ** 2 / mu_reg) / (reg.sum() - len(p0)))
    print("primary fit on %d replicates: %s  phi=%.3f"
          % (len(K), ";".join("%s=%.4g" % x for x in zip(pn, p)), phi))
    # sanity: must reproduce notes/26 (K = 108.0 at D = 65, m = 933)
    print("check: D=65, m=933 -> K_hat = %.1f (notes/26: 108.0)"
          % s27.invert(65.0, 933.0, mu_f, p))

    boots = []
    for _ in range(a.boot):
        idx = rng.integers(0, len(K), len(K))
        boots.append(s27.fit(mu_f, list(p), K[idx], m[idx], D[idx],
                             quick=True).x)

    out = []

    def assess(label, r, params):
        k_hat = s27.invert(r["D"], r["m"], mu_f, params)
        if not np.isfinite(k_hat):
            lo = hi = float("nan")
        else:
            grid = np.arange(max(1.0, 0.25 * k_hat), 4.0 * k_hat + 5, 0.5)
            lo, hi = s68.calib_interval(r["D"], r["m"], mu_f, p, boots, phi,
                                        grid, rng)
        out.append({"set": label, "demes": r["demes"], "rho": r["rho"],
                    "replicate": r["rep"], "K_true": int(r["K"]),
                    "m": int(r["m"]), "D_exact": int(r["D"]),
                    "mean_pairwise_divergence": r["div"],
                    "polymorphic_columns": r["poly"],
                    "K_hat": round(k_hat, 1),
                    "calib_lo95": round(lo, 1), "calib_hi95": round(hi, 1),
                    "ratio_Khat_to_K": round(k_hat / r["K"], 3),
                    "covered": bool(lo <= r["K"] <= hi)})
        o = out[-1]
        print("%-6s rho=%-7g rep=%d K=%4d D=%3d m=%4d -> K_hat=%6.1f "
              "[%5.1f, %5.1f] ratio %.2f %s"
              % (label, r["rho"], r["rep"], r["K"], r["D"], r["m"], k_hat,
                 lo, hi, o["ratio_Khat_to_K"], "ok" if o["covered"] else "MISS"))

    for spec in a.heldout:
        label, path = spec.split("=", 1)
        for r in load(path):
            assess(label, r, p)

    # leave-one-out reference on the fitting set, K >= 20 only
    for i, r in enumerate(fit_rows):
        if r["K"] < 20:
            continue
        sel = np.ones(len(K), bool)
        sel[i] = False
        pl = s27.fit(mu_f, list(p), K[sel], m[sel], D[sel], quick=True).x
        assess("loo_panmictic", r, pl)

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    print("\nsummary (geometric-mean K_hat/K, coverage of 95% interval)")
    summ = []
    for label in sorted({o["set"] for o in out}):
        for rho in sorted({o["rho"] for o in out if o["set"] == label}) + [None]:
            sub = [o for o in out if o["set"] == label
                   and (rho is None or o["rho"] == rho)]
            rat = np.array([o["ratio_Khat_to_K"] for o in sub])
            summ.append({"set": label, "rho": "all" if rho is None else rho,
                         "replicates": len(sub),
                         "K_true_mean": round(float(np.mean([o["K_true"] for o in sub])), 1),
                         "K_hat_mean": round(float(np.mean([o["K_hat"] for o in sub])), 1),
                         "geo_mean_ratio": round(float(np.exp(np.mean(np.log(rat)))), 3),
                         "min_ratio": round(float(rat.min()), 3),
                         "max_ratio": round(float(rat.max()), 3),
                         "coverage": "%d/%d" % (sum(o["covered"] for o in sub), len(sub))})
            s = summ[-1]
            print("  %-14s rho=%-7s n=%2d K=%6.1f K_hat=%6.1f ratio %.2f "
                  "(%.2f-%.2f) covered %s"
                  % (label, s["rho"], s["replicates"], s["K_true_mean"],
                     s["K_hat_mean"], s["geo_mean_ratio"], s["min_ratio"],
                     s["max_ratio"], s["coverage"]))
    spath = a.out.replace(".csv", "_summary.csv")
    with open(spath, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summ[0]))
        w.writeheader()
        w.writerows(summ)
    print("wrote %s and %s" % (a.out, spath))


if __name__ == "__main__":
    main()
