#!/usr/bin/env python3
"""
Fit the growing-pool form (equation 3 of scripts/27_detection_correction.py)
to the real re-detection curve and to the simulated screens, and ask whether
the pool of detectable events is fixed along a rarefaction curve. If it is
not, an asymptotic richness estimator applied to that curve is estimating
nothing in particular.

    python3 scripts/30_growing_pool.py --real results/tables/recomb_subsample_screen.csv \
        --sim results/tables/recomb_sim_truth.csv --out results/tables/growing_pool
"""
import argparse, csv, importlib.util, math
import numpy as np
from scipy.optimize import minimize

def load(path):
    spec = importlib.util.spec_from_file_location("dc", path)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--real", required=True)
    ap.add_argument("--sim", required=True)
    ap.add_argument("--dc-module", default="scripts/27_detection_correction.py")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    dc = load(a.dc_module)

    # --- does the simulation show a growing pool? K is measured there.
    sim = dc.load_sim(a.sim)
    print("simulated true topology changes against sample size, by rate")
    print("(if K were fixed along a rarefaction curve these rows would be flat;"
          "\n the coalescent prediction is growth like the harmonic number H_n)")
    rhos = sorted({r["rho"] for r in sim})
    for rho in rhos:
        g = [r for r in sim if r["rho"] == rho]
        ns = sorted({r["n"] for r in g})
        ks = [np.mean([r["K"] for r in g if r["n"] == n]) for n in ns]
        hs = dc.harmonic(np.array(ns, dtype=float))
        print("  rho %8.1e  " % rho
              + "  ".join("n=%d K=%.1f K/H=%.1f" % (n, k, k / h)
                          for n, k, h in zip(ns, ks, hs)))

    rows = []
    for crit, col in [("bp_bin_50nt", "strain_pair_bp"),
                      ("signature_exact", "signature_exact")]:
        by = {}
        for r in csv.DictReader(open(a.real)):
            if r["status"] != "ok" or int(r["n"]) == 96:
                continue
            by.setdefault(int(r["n"]), []).append(r)
        ns = sorted(by)
        m = np.array([np.mean([float(x["triplets_used"]) for x in by[n]]) for n in ns])
        D = np.array([np.mean([float(x[col]) for x in by[n]]) for n in ns])

        def nll(p):
            mu = np.maximum(dc.mu_growing(m, p), 1e-9)
            return float(np.sum(mu - D * np.log(mu)))

        best = None
        for k0 in [0.0, 1.0, 2.0, 3.0]:
            for la0 in [-4.0, -2.0, 0.0]:
                for s0 in [1.0]:
                    r = minimize(nll, [k0, la0, s0], method="Nelder-Mead",
                                 options={"maxiter": 40000, "fatol": 1e-11})
                    if best is None or r.fun < best.fun:
                        best = r
        kappa, alpha, s = math.exp(best.x[0]), math.exp(best.x[1]), best.x[2]
        pred = dc.mu_growing(m, best.x)
        # fixed-pool comparison on the same points, same parameter count
        p_sim = None
        chi = float(np.sum((D - pred) ** 2 / np.maximum(pred, 1e-9)))
        print("\n%s: growing pool, kappa = %.3f, alpha = %.4g, s = %.3f"
              % (crit, kappa, alpha, s))
        print("   Pearson chi2 = %.2f on %d points (3 parameters)" % (chi, len(ns)))
        for i, n in enumerate(ns):
            K_i = kappa * dc.harmonic(np.array([m[i]]))[0]
            print("     n %4d  m %6.1f  observed %6.2f  predicted %6.2f  "
                  "pool K(m) = %6.1f  detected share %.2f"
                  % (n, m[i], D[i], pred[i], K_i, D[i] / K_i))
            rows.append({"criterion": crit, "n": n, "m_mean": round(float(m[i]), 1),
                         "observed_mean": round(float(D[i]), 2),
                         "predicted": round(float(pred[i]), 2),
                         "pool_K_at_m": round(float(K_i), 1),
                         "detected_share": round(float(D[i] / K_i), 3),
                         "kappa": round(kappa, 4), "alpha": "%.4g" % alpha,
                         "s": round(s, 3)})
        for m933 in [933.0]:
            K_933 = kappa * dc.harmonic(np.array([m933]))[0]
            d_933 = dc.mu_growing(np.array([m933]), best.x)[0]
            print("   extrapolated to m = %.0f: pool K = %.1f, predicted "
                  "detections %.1f (observed 50 / 66)" % (m933, K_933, d_933))
            rows.append({"criterion": crit, "n": 933, "m_mean": m933,
                         "observed_mean": "", "predicted": round(float(d_933), 2),
                         "pool_K_at_m": round(float(K_933), 1),
                         "detected_share": "", "kappa": round(kappa, 4),
                         "alpha": "%.4g" % alpha, "s": round(s, 3)})

    path = a.out + "_real_curve.csv"
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("\nwrote", path)

if __name__ == "__main__":
    main()
