#!/usr/bin/env python3
"""
The detection correction of notes/22 re-tested and re-fitted with known-truth
screens at the real sample size, n = 933.

    python3 \
        scripts/68_sim933_detection_correction.py \
        --sim results/tables/recomb_sim_truth.csv \
        --sim933 results/tables/recomb_sim933_truth.csv \
        --real-triplets results/recombination_full/msv933_3seq_triplets.csv \
        --out results/tables/detection_correction_n933

Why. notes/22 inverted equation (2) for the real screen (66 exact signatures,
m = 933 flagged children) and got 92 without a spurious term and 52 with one.
The two differ only in how the spurious term c*m extrapolates from m <= 300 to
m = 933. Forty n = 933 screens with known truth (scripts/22 --emit-only, 3SEQ
on GLBRC, collapsed by scripts/22 --ingest into recomb_sim933_truth.csv) put
m = 933 inside the data, so the choice is no longer an extrapolation.

What it does.
  1. Out-of-sample test: fit every model of scripts/27 on n <= 300, predict
     the n = 933 replicates. This says which of the two extrapolations was
     right.
  2. Refit every model on all 199 replicates; compare by AIC and dispersion.
  3. Invert the selected model at the real D and m, with a calibration
     (inverse-prediction) interval: the set of K at which the observed D lies
     inside the central 95% of the predictive distribution of D given K. The
     predictive distribution combines parameter uncertainty (case bootstrap of
     the replicates) with replicate-to-replicate scatter (quasi-Poisson,
     dispersion estimated from the n = 933 replicates' residuals). A bootstrap
     of the fit alone, as in scripts/27, leaves out the second part and is too
     narrow for a single observed screen.
  4. Model-free cross-check: inverse regression of log K on log D among the
     n = 933 replicates alone, with its 95% prediction interval.

The real D is computed here, under both signature definitions: the one the
simulation uses (scripts/22 group(): breakpoint string only) and the one the
real screen was reported with (scripts/17: parent-strain pair + breakpoints).
They differ, 65 vs 66 exact and 43 vs 50 binned; the like-for-like inversion
uses the simulation's definition.
"""

import argparse
import csv
import importlib.util
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


s27 = _load("s27", "27_detection_correction.py")   # models, fit, invert


def group_real(path, tol=50):
    """scripts/22 group() on the real screen, without importing msprime."""
    sig_exact, bp_bin, used = set(), set(), 0
    for r in csv.DictReader(open(path)):
        cell = r["breakpoints"].split(",")[0].strip()
        mids = []
        for part in cell.split("&"):
            a, b = part.strip().split("-")
            mids.append((int(a) + int(b)) / 2.0)
        if len(mids) != 2:
            continue
        used += 1
        sig_exact.add(cell)
        bp_bin.add(tuple(int(x // tol) for x in mids))
    return {"signature_exact": len(sig_exact), "bp_bin_50nt": len(bp_bin)}, used


def arrays(rows, crit):
    K = np.array([r["K"] for r in rows])
    m = np.array([r["m"] for r in rows])
    D = np.array([r[crit] for r in rows])
    n = np.array([r["n"] for r in rows])
    keep = K > 0
    return K[keep], m[keep], D[keep], n[keep]


def calib_interval(D_obs, m_obs, mu_f, p_hat, boots, phi, K_grid, rng,
                   draws=400):
    """
    Inverse-prediction interval. For each K on the grid, the predictive
    distribution of D is mu_b(K) + quasi-Poisson noise with variance
    phi*mu_b(K), over bootstrap parameter sets b. K is inside the interval
    when D_obs lies between the 2.5% and 97.5% predictive quantiles.
    """
    inside = []
    P = np.array(boots)
    for K in K_grid:
        mus = np.array([mu_f(np.array([K]), np.array([m_obs]), pb)[0]
                        for pb in P])
        mus = np.maximum(mus, 1e-9)
        sims = (mus[:, None] + rng.standard_normal((len(mus), draws))
                * np.sqrt(phi * mus)[:, None]).ravel()
        lo, hi = np.quantile(sims, [0.025, 0.975])
        inside.append(lo <= D_obs <= hi)
    inside = np.array(inside)
    if not inside.any():
        return float("nan"), float("nan")
    ks = K_grid[inside]
    return float(ks.min()), float(ks.max())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim", required=True)
    ap.add_argument("--sim933", required=True)
    ap.add_argument("--real-triplets", required=True)
    ap.add_argument("--reported", default="signature_exact=66,bp_bin_50nt=50",
                    help="real counts as reported under scripts/17's "
                         "strain-pair definitions, for the sensitivity row")
    ap.add_argument("--m-real", type=float, default=933.0)
    ap.add_argument("--boot", type=int, default=300)
    ap.add_argument("--seed", type=int, default=20261208)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    small = s27.load_sim(a.sim)
    big = s27.load_sim(a.sim933)
    allr = small + big
    real_like, m_used = group_real(a.real_triplets)
    reported = {k: float(v) for k, v in
                (kv.split("=") for kv in a.reported.split(","))}
    print("replicates: n<=300 %d, n=933 %d" % (len(small), len(big)))
    print("real screen, simulation definition: %s from m = %d rows"
          % (real_like, m_used))
    print("real screen, reported (strain-pair) definition: %s" % reported)

    rows_oos, rows_fit, rows_inv, rows_tier = [], [], [], []
    rng = np.random.default_rng(a.seed)

    for crit in s27.CRITERIA:
        print("\n=================== %s" % crit)
        Ks, ms, Ds, ns = arrays(small, crit)
        Kb, mb, Db, nb = arrays(big, crit)
        Ka, ma, Da, na = arrays(allr, crit)

        # ---- 1. out-of-sample: trained on n <= 300, predict n = 933
        print("  trained on n<=300 (%d), predicting n=933 (%d with K>0)"
              % (len(Ks), len(Kb)))
        for name, (mu_f, p0, pn) in s27.MODELS.items():
            r = s27.fit(mu_f, p0, Ks, ms, Ds)
            pred = mu_f(Kb, mb, r.x)
            rel = float(np.mean(np.abs(pred - Db) / np.maximum(Db, 1)))
            bias = float(np.mean(pred - Db))
            sub = Kb >= 20      # the density range that brackets the real D
            rel20 = float(np.mean(np.abs(pred[sub] - Db[sub]) / Db[sub]))
            rows_oos.append({"criterion": crit, "model": name,
                             "trained_on": "n<=300", "predicted": "n=933",
                             "mean_abs_rel_err": round(rel, 3),
                             "mean_abs_rel_err_K_ge_20": round(rel20, 3),
                             "bias": round(bias, 2)})
            print("    %-13s rel err %5.2f (K>=20: %5.2f)  bias %+7.2f"
                  % (name, rel, rel20, bias))

        # ---- 2. refit on all replicates, and on the n = 933 replicates alone
        #      (at n = 933, m is ~933 whenever K >= 20, so the second is a
        #      D-versus-K curve at the real m with no extrapolation in m).
        #      Dispersion at n = 933 is computed over the K >= 20 replicates:
        #      that is the density range bracketing the real D, and at K <= 5
        #      the model mean can be ~0 where D = 0, which is undefined.
        reg = Kb >= 20
        fits = {}
        for scope, (KK, mm_, DD) in [("all", (Ka, ma, Da)),
                                     ("n933_only", (Kb, mb, Db))]:
            for name, (mu_f, p0, pn) in s27.MODELS.items():
                r = s27.fit(mu_f, p0, KK, mm_, DD)
                fits[(scope, name)] = r.x
                k = len(p0)
                mu_fit = mu_f(KK, mm_, r.x)
                mu_reg = np.maximum(mu_f(Kb[reg], mb[reg], r.x), 1e-9)
                disp_fit = s27.pearson_dispersion(mu_fit, DD, k)
                disp_reg = float(np.sum((Db[reg] - mu_reg) ** 2 / mu_reg)
                                 / (reg.sum() - k))
                rows_fit.append({"criterion": crit, "fit_scope": scope,
                                 "model": name,
                                 "params": ";".join("%s=%.4g" % (x, y)
                                                    for x, y in zip(pn, r.x)),
                                 "nll": round(float(r.fun), 2),
                                 "aic_up_to_constant": round(2 * r.fun + 2 * k, 2),
                                 "pearson_dispersion_fit": round(disp_fit, 2),
                                 "pearson_dispersion_n933_K_ge_20": round(disp_reg, 2),
                                 "n_replicates": len(KK)})
                print("  %-9s %-13s %-40s AIC %10.2f disp %5.2f (n933 K>=20 %5.2f)"
                      % (scope, name, rows_fit[-1]["params"],
                         2 * r.fun + 2 * k, disp_fit, disp_reg))

        # residuals by n = 933 tier for the two occupancy models
        rhos = np.array([r["rho"] for r in big if r["K"] > 0])
        for scope, name in [(sc, nm) for sc in ("all", "n933_only")
                            for nm in ("dirichlet", "dirichlet_fp")]:
            mu_f = s27.MODELS[name][0]
            for rho in sorted(set(rhos)):
                sel = rhos == rho
                rows_tier.append({
                    "criterion": crit, "fit_scope": scope, "model": name,
                    "rho": rho,
                    "replicates_K_gt_0": int(sel.sum()),
                    "K_mean": round(float(Kb[sel].mean()), 1),
                    "m_mean": round(float(mb[sel].mean()), 1),
                    "D_observed_mean": round(float(Db[sel].mean()), 2),
                    "D_predicted_mean": round(float(
                        mu_f(Kb[sel], mb[sel], fits[(scope, name)]).mean()),
                        2)})

        # ---- 3. inversion with a calibration interval, both occupancy models
        D_targets = [("simulation_definition", float(real_like[crit])),
                     ("reported_strain_pair_definition", reported[crit])]
        for scope, name in [(sc, nm) for sc in ("all", "n933_only")
                            for nm in ("dirichlet", "dirichlet_fp")]:
            mu_f, p0, pn = s27.MODELS[name]
            p = fits[(scope, name)]
            KK, mm_, DD = (Ka, ma, Da) if scope == "all" else (Kb, mb, Db)
            mu_reg = np.maximum(mu_f(Kb[reg], mb[reg], p), 1e-9)
            phi = float(np.sum((Db[reg] - mu_reg) ** 2 / mu_reg)
                        / (reg.sum() - len(p0)))
            boots = []
            for _ in range(a.boot):
                idx = rng.integers(0, len(KK), len(KK))
                rb = s27.fit(mu_f, list(p), KK[idx], mm_[idx], DD[idx],
                             quick=True)
                boots.append(rb.x)
            for label, D_obs in D_targets:
                k_hat = s27.invert(D_obs, a.m_real, mu_f, p)
                kb = np.array([s27.invert(D_obs, a.m_real, mu_f, pb)
                               for pb in boots])
                kb = kb[np.isfinite(kb)]
                grid = np.arange(max(1.0, 0.3 * k_hat), 3.0 * k_hat, 0.5)
                lo, hi = calib_interval(D_obs, a.m_real, mu_f, p, boots, phi,
                                        grid, rng)
                spur = (math.exp(p[2]) * a.m_real) if name == "dirichlet_fp" else 0.0
                rows_inv.append({
                    "criterion": crit, "fit_scope": scope, "model": name,
                    "real_D_definition": label,
                    "D_obs": D_obs, "m": a.m_real, "K_hat": round(k_hat, 1),
                    "fit_only_lo95": round(float(np.quantile(kb, 0.025)), 1),
                    "fit_only_hi95": round(float(np.quantile(kb, 0.975)), 1),
                    "calibration_lo95": round(lo, 1),
                    "calibration_hi95": round(hi, 1),
                    "dispersion_n933": round(phi, 2),
                    "spurious_signatures_at_m": round(spur, 1),
                    "params": ";".join("%s=%.4g" % (x, y) for x, y in zip(pn, p)),
                    "boot": a.boot})
                print("  invert %-9s %-13s %-32s D=%4.0f -> K=%6.1f  fit-only "
                      "%5.1f-%5.1f  calibration %5.1f-%5.1f  (phi %.2f, "
                      "spurious %.1f)"
                      % (scope, name, label, D_obs, k_hat,
                         rows_inv[-1]["fit_only_lo95"],
                         rows_inv[-1]["fit_only_hi95"], lo, hi, phi, spur))

        # ---- 4. model-free cross-check: log K on log D, n = 933 only, K >= 20
        sel = (Kb >= 20) & (Db > 0)
        X = np.column_stack([np.ones(sel.sum()), np.log(Db[sel])])
        y = np.log(Kb[sel])
        beta, res, *_ = np.linalg.lstsq(X, y, rcond=None)
        dof = sel.sum() - 2
        s2 = float(np.sum((y - X @ beta) ** 2) / dof)
        XtXi = np.linalg.inv(X.T @ X)
        from scipy.stats import t as tdist
        for label, D_obs in D_targets:
            x0 = np.array([1.0, math.log(D_obs)])
            se = math.sqrt(s2 * (1 + x0 @ XtXi @ x0))
            q = tdist.ppf(0.975, dof)
            yhat = float(x0 @ beta)
            rows_inv.append({
                "criterion": crit, "fit_scope": "n933_K_ge_20",
                "model": "inverse_regression_logK_logD",
                "real_D_definition": label, "D_obs": D_obs, "m": a.m_real,
                "K_hat": round(math.exp(yhat), 1),
                "fit_only_lo95": "", "fit_only_hi95": "",
                "calibration_lo95": round(math.exp(yhat - q * se), 1),
                "calibration_hi95": round(math.exp(yhat + q * se), 1),
                "dispersion_n933": "", "spurious_signatures_at_m": "",
                "params": "b0=%.4g;b1=%.4g;resid_sd=%.4g;n=%d"
                          % (beta[0], beta[1], math.sqrt(s2), sel.sum()),
                "boot": ""})
            print("  inverse regression (n=933, K>=20, %d reps) %-32s D=%4.0f "
                  "-> K=%6.1f  95%% PI %5.1f-%5.1f"
                  % (sel.sum(), label, D_obs, math.exp(yhat),
                     math.exp(yhat - q * se), math.exp(yhat + q * se)))

    for nm, rows in [("oos", rows_oos), ("fits", rows_fit),
                     ("inversion", rows_inv), ("tiers", rows_tier)]:
        path = "%s_%s.csv" % (a.out, nm)
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print("wrote %s" % path)


if __name__ == "__main__":
    main()
