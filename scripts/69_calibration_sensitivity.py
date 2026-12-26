#!/usr/bin/env python3
"""
How much of the corrected event count depends on parts of the calibration a
referee can question?

Three questions, three answers, all from the replicates already in hand.

  1. The real screen reports 65 exact signatures, and no simulated n = 933
     replicate landed near that value: the rate tiers bracket it but do not
     cover it. So the inversion reads across a gap. Three tests of how much
     that matters: leave each rate tier out of the fit and re-invert; jackknife
     the 40 replicates one at a time; and fit on the replicates local to the
     observed count alone, discarding the far tiers.

  2. Each tier holds eight replicates. The jackknife above, and a case
     bootstrap, say what that buys.

  3. The calibration is panmictic and MSV is not. Population structure makes
     the clade shares of a recombination event more uneven, which in this
     model means a smaller alpha. So fix alpha across a grid that spans the
     fitted value down to the skew implied by the real screen's own
     multiplicity distribution, refit the other parameters, and re-invert.
     The direction and the size of the bias are then bounded without a new
     simulation.

    python3 69_calibration_sensitivity.py --sim ... --sim933 ... \
        --real-triplets ... --out results/tables/calibration_sensitivity
"""
import argparse, csv, importlib.util, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent

def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod

s27 = _load("s27", "27_detection_correction.py")
s68 = _load("s68", "68_sim933_detection_correction.py")


def arrays(rows, crit):
    K = np.array([r["K"] for r in rows]); m = np.array([r["m"] for r in rows])
    D = np.array([r[crit] for r in rows]); rho = np.array([r["rho"] for r in rows])
    keep = K > 0
    return K[keep], m[keep], D[keep], rho[keep]


def fit_fixed_alpha(K, m, D, log_alpha, p0=(1.3, -4.0)):
    """dirichlet_fp with log_alpha held fixed; s and log_c free."""
    from scipy.optimize import minimize
    def nll(q):
        p = np.array([q[0], log_alpha, q[1]])
        mu = np.maximum(s27.mu_dirichlet_fp(K, m, p), 1e-12)
        return float(np.sum(mu - D * np.log(mu)))
    best = None
    for j in (0.0, 0.5, -0.5):
        r = minimize(nll, [p0[0] * (1 + j), p0[1] + j], method="Nelder-Mead",
                     options={"maxiter": 20000, "xatol": 1e-8, "fatol": 1e-10})
        if best is None or r.fun < best.fun:
            best = r
    return np.array([best.x[0], log_alpha, best.x[1]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim", required=True)
    ap.add_argument("--sim933", required=True)
    ap.add_argument("--real-triplets", required=True)
    ap.add_argument("--m-real", type=float, default=933.0)
    ap.add_argument("--boot", type=int, default=400)
    ap.add_argument("--seed", type=int, default=20261208)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    big = s27.load_sim(a.sim933)
    small = s27.load_sim(a.sim)
    real_like, m_used = s68.group_real(a.real_triplets)
    rng = np.random.default_rng(a.seed)
    mu_f, p0, pn = s27.MODELS["dirichlet_fp"]
    rows = []

    for crit in ("signature_exact", "bp_bin_50nt"):
        D_obs = float(real_like[crit])
        K, m, D, rho = arrays(big, crit)
        reg = K >= 20
        print("\n================ %s   real D = %.0f, m = %d" % (crit, D_obs, m_used))

        # ---------- 0. the gap, described
        d_sorted = np.sort(D)
        near = np.abs(D - D_obs)
        print("  simulated D at n=933: min %.0f max %.0f ; %d of %d replicates "
              "within +-20 of the observed %.0f ; nearest replicate is %.0f away"
              % (D.min(), D.max(), int((near <= 20).sum()), len(D), D_obs, near.min()))
        below = D[D < D_obs]; above = D[D > D_obs]
        rows.append({"criterion": crit, "test": "gap_description", "label": "",
                     "K_hat": "", "value": "",
                     "detail": "D_obs=%.0f; simulated D range %.0f-%.0f; "
                               "nearest replicate |dD|=%.0f; %d replicates below, "
                               "%d above; closest below %.0f, closest above %.0f; "
                               "%d within +-20"
                               % (D_obs, D.min(), D.max(), near.min(), len(below),
                                  len(above), below.max() if len(below) else float('nan'),
                                  above.min() if len(above) else float('nan'),
                                  int((near <= 20).sum()))})

        # ---------- reference fit, all 40 replicates
        p_full = s27.fit(mu_f, p0, K, m, D).x
        k_full = s27.invert(D_obs, a.m_real, mu_f, p_full)
        print("  reference fit (all %d reps): K = %.1f   %s"
              % (len(K), k_full, ";".join("%s=%.4g" % z for z in zip(pn, p_full))))
        rows.append({"criterion": crit, "test": "reference", "label": "all_40",
                     "K_hat": round(k_full, 1), "value": len(K),
                     "detail": ";".join("%s=%.4g" % z for z in zip(pn, p_full))})

        # ---------- 1a. leave one rate tier out
        for r0 in sorted(set(rho)):
            sel = rho != r0
            p = s27.fit(mu_f, p0, K[sel], m[sel], D[sel]).x
            k = s27.invert(D_obs, a.m_real, mu_f, p)
            print("    drop rho=%-8.1e (%2d reps left): K = %6.1f  (%+6.1f%%)"
                  % (r0, sel.sum(), k, 100 * (k - k_full) / k_full))
            rows.append({"criterion": crit, "test": "leave_one_rate_tier_out",
                         "label": "drop_rho_%g" % r0, "K_hat": round(k, 1),
                         "value": int(sel.sum()),
                         "detail": "change %+.1f%%" % (100 * (k - k_full) / k_full)})

        # ---------- 1b. local fit: replicates whose D brackets the observed
        for lo_f, hi_f in ((0.5, 2.0), (0.33, 3.0)):
            sel = (D >= lo_f * D_obs) & (D <= hi_f * D_obs)
            if sel.sum() < 5:
                continue
            p = s27.fit(mu_f, p0, K[sel], m[sel], D[sel]).x
            k = s27.invert(D_obs, a.m_real, mu_f, p)
            print("    local fit, D in [%.0f, %.0f] (%d reps): K = %6.1f  (%+6.1f%%)"
                  % (lo_f * D_obs, hi_f * D_obs, sel.sum(), k,
                     100 * (k - k_full) / k_full))
            rows.append({"criterion": crit, "test": "local_fit",
                         "label": "D_in_%gx_%gx" % (lo_f, hi_f),
                         "K_hat": round(k, 1), "value": int(sel.sum()),
                         "detail": "change %+.1f%%" % (100 * (k - k_full) / k_full)})

        # ---------- 2. jackknife over replicates, and a case bootstrap
        ks = []
        for i in range(len(K)):
            sel = np.ones(len(K), bool); sel[i] = False
            p = s27.fit(mu_f, list(p_full), K[sel], m[sel], D[sel], quick=True).x
            ks.append(s27.invert(D_obs, a.m_real, mu_f, p))
        ks = np.array([x for x in ks if np.isfinite(x)])
        print("  jackknife over single replicates: K %.1f-%.1f (sd %.1f)"
              % (ks.min(), ks.max(), ks.std(ddof=1)))
        rows.append({"criterion": crit, "test": "jackknife_one_replicate",
                     "label": "range", "K_hat": "%.1f-%.1f" % (ks.min(), ks.max()),
                     "value": len(ks), "detail": "sd %.1f" % ks.std(ddof=1)})

        kb = []
        for _ in range(a.boot):
            idx = rng.integers(0, len(K), len(K))
            p = s27.fit(mu_f, list(p_full), K[idx], m[idx], D[idx], quick=True).x
            kb.append(s27.invert(D_obs, a.m_real, mu_f, p))
        kb = np.array([x for x in kb if np.isfinite(x)])
        print("  case bootstrap of the replicates: K 95%% %.1f-%.1f"
              % (np.quantile(kb, .025), np.quantile(kb, .975)))
        rows.append({"criterion": crit, "test": "case_bootstrap", "label": "95pct",
                     "K_hat": "%.1f-%.1f" % (np.quantile(kb, .025),
                                             np.quantile(kb, .975)),
                     "value": len(kb), "detail": "B=%d" % a.boot})

        # ---------- 3. share skew: alpha fixed on a grid
        # alpha implied by the real screen's own multiplicity distribution,
        # by moments: Var/mean of children per signature under a Dirichlet
        # with K categories and m draws.
        mult, Kobs, m_obs2 = None, None, None
        try:
            mm = s27.real_multiplicities(a.real_triplets)
            key = "signature_exact" if crit == "signature_exact" else "bp_bin_50nt"
            counts = np.array(sorted(mm[key], reverse=True), float) if isinstance(mm, dict) else None
        except Exception as e:
            counts = None
            print("  (multiplicities unavailable: %s)" % e)
        if counts is not None and counts.size:
            mtot = counts.sum(); Kc = counts.size
            cv2 = counts.var(ddof=1) / counts.mean() ** 2
            # Dirichlet-multinomial: Var(x_i)/E = (m-1)/(K*a+1)*... ; use the
            # standard moment estimator for the Dirichlet precision
            a_mom = max((Kc - 1 - cv2 * (Kc - 1)) / max(cv2 * Kc * (Kc - 1), 1e-9), 1e-4) \
                if cv2 > 0 else 1.0
            print("  real multiplicities: K_obs=%d, m=%.0f, CV^2=%.2f -> "
                  "moment alpha ~ %.3g" % (Kc, mtot, cv2, a_mom))
            rows.append({"criterion": crit, "test": "real_multiplicity_skew",
                         "label": "moment_alpha", "K_hat": "", "value": round(a_mom, 4),
                         "detail": "K_obs=%d m=%.0f CV2=%.2f" % (Kc, mtot, cv2)})
        for la in (-6.0, -4.0, -2.0, -1.0, 0.0, 1.0, 3.0, 14.7):
            p = fit_fixed_alpha(K, m, D, la)
            k = s27.invert(D_obs, a.m_real, mu_f, p)
            print("    alpha = %10.4g : K = %7.1f  (%+6.1f%%)  s=%.4g c=%.3g"
                  % (math.exp(la), k, 100 * (k - k_full) / k_full,
                     p[0], math.exp(p[2])))
            rows.append({"criterion": crit, "test": "alpha_fixed",
                         "label": "alpha_%.4g" % math.exp(la),
                         "K_hat": round(k, 1), "value": round(math.exp(la), 6),
                         "detail": "s=%.4g c=%.4g change %+.1f%%"
                                   % (p[0], math.exp(p[2]),
                                      100 * (k - k_full) / k_full)})

    path = "%s.csv" % a.out
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print("\nwrote %s" % path)


if __name__ == "__main__":
    main()
