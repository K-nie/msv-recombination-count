#!/usr/bin/env python3
"""
Analysis 2: how many sequences does a corrected event count need?

Turns the fitted detection model (equation 2 plus the spurious term,
scripts/27) into a sample-size rule: for a population whose recombination
history gives R topology-changing events per unit of the harmonic number,
what precision does the corrected count K_hat reach with n sequences?

Three ingredients, each checked against the 199 known-truth screens before
it is used:

1. Growth of the true count with n.  For a constant-size panmictic
   coalescent the expected number of recombinations in a sample's ancestry
   is proportional to H(n-1) = sum_{i<n} 1/i (Griffiths & Marjoram 1997;
   Hudson & Kaplan 1985).  Topology changes are a subset, so K(n) = R H(n-1)
   is an assumption; it is tested per rho tier (K/H must be flat in n).
2. Flagged children.  m(n) is taken from the screens (m/n per tier).
3. Precision.  Delta method: Var(ln K_hat) = (dlnK/dlnD)^2 phi / mu  +
   Var_boot(ln K_hat at D = mu).  The first term is the replicate-to-replicate
   scatter of D (quasi-Poisson, phi estimated), the second the fit
   uncertainty from a case bootstrap.  The prediction is validated against
   the empirical SD of ln(K_hat/K) per (rho, n) tier, leave-one-replicate-out,
   before any curve is drawn.

The rule is then a curve: predicted 95% relative half-width of K_hat against
n, for several R, and the n at which it first falls under a target.  It also
marks the n below which the sample itself limits any one-row-per-sequence
screen (K > n, notes/29), so the two limits are not confused.

    python3 scripts/85_design_rule.py \
        --sim results/tables/recomb_sim_truth.csv \
        --sim933 results/tables/recomb_sim933_truth.csv \
        --out results/tables/design_rule --boot 200
"""

import argparse
import csv
import importlib.util
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


s27 = _load("s27", "27_detection_correction.py")
CRIT = "signature_exact"


def H(n):
    return float(np.sum(1.0 / np.arange(1, n)))


def cond(D, m, mu_f, p, frac=0.01):
    k0 = s27.invert(D, m, mu_f, p)
    k1 = s27.invert(D * (1 + frac), m, mu_f, p)
    if not (np.isfinite(k0) and np.isfinite(k1)) or k0 <= 0:
        return float("inf")
    return math.log(k1 / k0) / math.log(1 + frac)


def sd_lnK(K, m, mu_f, p, boots, phi):
    """Predicted SD of ln K_hat for a screen whose truth is (K, m)."""
    mu = float(mu_f(np.array([K]), np.array([m]), p)[0])
    c = cond(mu, m, mu_f, p)
    if not np.isfinite(c):
        return float("inf"), mu, c
    v_scatter = c ** 2 * phi / mu
    kb = np.array([s27.invert(mu, m, mu_f, pb) for pb in boots])
    kb = kb[np.isfinite(kb) & (kb > 0)]
    v_fit = float(np.var(np.log(kb))) if len(kb) > 10 else float("inf")
    return math.sqrt(v_scatter + v_fit), mu, c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim", required=True)
    ap.add_argument("--sim933", required=True)
    ap.add_argument("--boot", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261211)
    ap.add_argument("--targets", default="0.5,0.33,0.25")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    rows = s27.load_sim(a.sim) + s27.load_sim(a.sim933)
    rows = [r for r in rows if r["K"] > 0]
    K = np.array([r["K"] for r in rows])
    m = np.array([r["m"] for r in rows])
    D = np.array([r[CRIT] for r in rows])
    n = np.array([r["n"] for r in rows])
    rho = np.array([r["rho"] for r in rows])
    print("replicates with K > 0: %d" % len(K))

    mu_f, p0, pn = s27.MODELS["dirichlet_fp"]
    p = s27.fit(mu_f, p0, K, m, D).x
    mu_all = np.maximum(mu_f(K, m, p), 1e-9)
    reg = K >= 20
    phi = float(np.sum((D[reg] - mu_all[reg]) ** 2 / mu_all[reg])
                / (reg.sum() - 3))
    print("fit (all n): %s  phi(K>=20)=%.3f"
          % (";".join("%s=%.4g" % x for x in zip(pn, p)), phi))
    boots = []
    for _ in range(a.boot):
        idx = rng.integers(0, len(K), len(K))
        boots.append(s27.fit(mu_f, list(p), K[idx], m[idx], D[idx],
                             quick=True).x)

    # ---- 1. K(n) = R H(n-1): is K/H flat in n within a rho tier?
    growth = []
    for r_ in sorted(set(rho)):
        for n_ in sorted(set(n)):
            sel = (rho == r_) & (n == n_)
            if not sel.any():
                continue
            growth.append({"rho": r_, "n": int(n_), "replicates": int(sel.sum()),
                           "K_mean": round(float(K[sel].mean()), 2),
                           "H_n_minus_1": round(H(int(n_)), 4),
                           "R_equals_K_over_H": round(float(K[sel].mean()) / H(int(n_)), 3),
                           "m_over_n": round(float((m[sel] / n[sel]).mean()), 3)})
    print("\nK/H(n-1) by tier")
    for g in growth:
        print("  rho=%-7g n=%4d K=%7.1f R=%7.2f m/n=%.2f"
              % (g["rho"], g["n"], g["K_mean"], g["R_equals_K_over_H"], g["m_over_n"]))

    # ---- 2. validation: predicted vs empirical SD of ln(K_hat/K), LOO
    khat = np.full(len(K), np.nan)
    for i in range(len(K)):
        sel = np.ones(len(K), bool)
        sel[i] = False
        pl = s27.fit(mu_f, list(p), K[sel], m[sel], D[sel], quick=True).x
        if D[i] > 0:
            khat[i] = s27.invert(D[i], m[i], mu_f, pl)
    val = []
    print("\nvalidation: SD of ln(K_hat/K), leave-one-out, against prediction")
    for r_ in sorted(set(rho)):
        for n_ in sorted(set(n)):
            sel = (rho == r_) & (n == n_) & np.isfinite(khat) & (khat > 0)
            if sel.sum() < 4:
                continue
            lr = np.log(khat[sel] / K[sel])
            emp_sd = float(np.std(lr, ddof=1))
            pred, mu_, c_ = sd_lnK(float(K[sel].mean()), float(m[sel].mean()),
                                   mu_f, p, boots, phi)
            val.append({"rho": r_, "n": int(n_), "replicates": int(sel.sum()),
                        "K_mean": round(float(K[sel].mean()), 1),
                        "bias_mean_lnratio": round(float(lr.mean()), 3),
                        "empirical_sd_lnratio": round(emp_sd, 3),
                        "predicted_sd_lnratio": round(pred, 3),
                        "conditioning": round(c_, 2),
                        "coverage_pm1.96sd": "%d/%d" % (
                            int(np.sum(np.abs(lr) <= 1.96 * pred)), int(sel.sum()))})
            v = val[-1]
            print("  rho=%-7g n=%4d K=%6.1f bias %+.3f  emp SD %.3f  pred SD %.3f "
                  " cond %.2f  cover %s"
                  % (r_, n_, v["K_mean"], v["bias_mean_lnratio"],
                     v["empirical_sd_lnratio"], v["predicted_sd_lnratio"],
                     v["conditioning"], v["coverage_pm1.96sd"]))
    e = np.array([v["empirical_sd_lnratio"] for v in val if v["K_mean"] >= 20])
    pr = np.array([v["predicted_sd_lnratio"] for v in val if v["K_mean"] >= 20])
    ok = np.isfinite(pr)
    print("  tiers with K>=20: %d; median predicted/empirical SD = %.2f; "
          "Spearman-free check: corr(log pred, log emp) = %.2f"
          % (ok.sum(), float(np.median(pr[ok] / e[ok])),
             float(np.corrcoef(np.log(pr[ok]), np.log(e[ok]))[0, 1])))

    # ---- 3. the design curve
    Rs = sorted({round(g["R_equals_K_over_H"], 1) for g in growth
                 if g["n"] == 933} | {round(108.0 / H(933), 2)})
    ns = np.unique(np.round(np.geomspace(20, 3000, 60)).astype(int))
    curve = []
    for R in Rs:
        for n_ in ns:
            Kn = R * H(int(n_))
            mn = float(n_)        # m/n = 1 once R >= ~7 (table above)
            if Kn < 1.5:
                continue
            sd, mu_, c_ = sd_lnK(Kn, mn, mu_f, p, boots, phi)
            curve.append({"R": R, "n": int(n_), "K_expected": round(Kn, 1),
                          "D_expected": round(mu_, 1),
                          "conditioning": round(c_, 2),
                          "sd_lnK": round(sd, 4),
                          "rel_halfwidth95": round(math.expm1(1.96 * sd), 3)
                          if np.isfinite(sd) else float("inf"),
                          "sample_limits_any_screen": bool(Kn > n_),
                          "within_simulated_range": bool(50 <= n_ <= 933
                                                         and 2 <= Kn <= 850)})
    targets = [float(x) for x in a.targets.split(",")]
    rule = []
    for R in Rs:
        sub = [c for c in curve if c["R"] == R]
        for t in targets:
            hit = [c for c in sub if c["rel_halfwidth95"] <= t]
            rule.append({"R": R, "target_rel_halfwidth95": t,
                         "n_required": hit[0]["n"] if hit else "not reached by 3000",
                         "K_at_n": hit[0]["K_expected"] if hit else "",
                         "within_simulated_range": hit[0]["within_simulated_range"] if hit else ""})
    print("\ndesign rule (smallest n reaching a 95% relative half-width)")
    for r_ in rule:
        print("  R=%-7s target %.2f -> n = %s (K = %s, in range %s)"
              % (r_["R"], r_["target_rel_halfwidth95"], r_["n_required"],
                 r_["K_at_n"], r_["within_simulated_range"]))
    msv = [c for c in curve if abs(c["R"] - round(108.0 / H(933), 2)) < 1e-9
           and c["n"] in (ns[np.argmin(np.abs(ns - 933))],)]
    if msv:
        print("  MSV (R = %.2f) at n ~ 933: predicted half-width %.2f"
              % (msv[0]["R"], msv[0]["rel_halfwidth95"]))

    for nm, rr in [("growth", growth), ("validation", val),
                   ("curve", curve), ("rule", rule)]:
        path = "%s_%s.csv" % (a.out, nm)
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rr[0]))
            w.writeheader()
            w.writerows(rr)
        print("wrote %s" % path)


if __name__ == "__main__":
    main()
