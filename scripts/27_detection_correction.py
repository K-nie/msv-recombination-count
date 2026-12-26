#!/usr/bin/env python3
"""
A derived correction for the number of recombination events a triplet screen
misses, fitted and validated against the known-truth simulation.

    python3 scripts/27_detection_correction.py \
        --sim results/tables/recomb_sim_truth.csv \
        --real results/tables/recomb_subsample_screen.csv \
        --out results/tables/detection_correction

The measured version of this result (scripts/24_detection_efficiency.py)
interpolates in recombination rate between simulated points. That is a
lookup table, it needs the simulation to cover the case in hand, and it
cannot be applied to a sample size the simulation did not run. What follows
is an expression instead.

THE MODEL

3SEQ reports one best-supported triplet per recombinant child, so a screen's
output is m rows, where m is the number of children flagged, and the event
count is the number of DISTINCT signatures among those m rows. Detection is
therefore an occupancy problem over children, not a per-event coin flip:

  * There are K true detectable recombination events in the sample's
    ancestry.
  * A flagged child's best triplet reflects one of them. Event i is the one
    reflected with probability q_i, with sum_i q_i = 1. q_i is essentially
    the share of flagged children descended from event i, so it is a clade
    frequency, and it is far from uniform: one ancestral exchange inherited
    by a large clade takes most of the mass (587 of the 933 real rows carry
    the same MSV-B x MSV-G signature).
  * Breakpoint estimation error splits a single event across more than one
    signature, so an event that is seen contributes s >= 1 distinct
    signatures.

With m independent draws,

  E[D | K, m] = s * sum_i [ 1 - (1 - q_i)^m ]                            (1)

Equation (1) is the Hudson-Kaplan / Wiuf point -- that a sample's data can
only ever reveal a subset of the recombination events in its history -- in
the form the output of a real screen actually takes. The sublinearity that
scripts/24 measures is a consequence of it rather than a separate fact:
holding m, every extra event makes every event rarer, so detections
accumulate more slowly than events.

Treating the clade shares as a random partition of unit mass,
q ~ Dirichlet(alpha, ..., alpha) with K parts, equation (1) has a closed
form, since each marginal is Beta(alpha, (K-1)alpha):

  E[D | K, m] = s * K * [ 1 - B(alpha, (K-1)alpha + m) / B(alpha, (K-1)alpha) ]
              = s * K * [ 1 - exp( lgamma((K-1)a + m) - lgamma((K-1)a)
                                 + lgamma(Ka)        - lgamma(Ka + m) ) ]   (2)

with a = alpha. Two parameters, both interpretable: alpha is how evenly
events are represented among flagged children (alpha -> infinity is uniform,
alpha -> 0 is one dominant event), and s is the splitting factor. alpha -> inf
reduces (2) to the uniform-occupancy form s*K*(1-(1-1/K)^m).

Three consequences, all of which are testable and are tested below.

  (i)  The correction. Given an observed D and m, solve (2) for K. This is
       an expression, not a lookup, and it extrapolates in m.
  (ii) The asymptote of a rarefaction curve of signatures estimates s*K, not
       K. Any asymptotic richness estimator applied to 3SEQ signatures
       therefore overestimates the event count by the splitting factor, and
       s is measurable from the simulation.
  (iii) The correction's conditioning. dK/dD grows without bound as D
       approaches its ceiling, so there is a D/ceiling beyond which the
       correction carries no information. That bound is computed rather than
       asserted.

MODELS COMPARED

  linear      mu = s * K                          (no loss; 1 parameter)
  power       mu = a * K^b                        (the phenomenological fit
                                                   that scripts/24's curve
                                                   implies; 2 parameters)
  uniform     mu = s * K * (1 - (1-1/K)^m)        (occupancy, even clades)
  uniform_fp  the above plus c*m                  (that, plus spurious
                                                   signatures; this is
                                                   equation (2)'s alpha -> inf
                                                   limit with the same term,
                                                   and it is what the n = 933
                                                   replicates select, where the
                                                   occupancy factor is
                                                   saturated and alpha is not
                                                   identified)
  dirichlet   equation (2)                        (occupancy, uneven clades)

Fitted by Poisson maximum likelihood on the individual replicates (the
response is a count), compared by AIC, and validated by holding out the
largest sample size and predicting it.
"""

import argparse
import csv
import json
import math

import numpy as np
from scipy.optimize import brentq, minimize
from scipy.special import gammaln
from scipy.stats import chi2

CRITERIA = {
    "bp_bin_50nt": "detected_bp_bin",
    "signature_exact": "detected_bp_exact",
}


# ---------------------------------------------------------------- models

def mu_linear(K, m, p):
    return p[0] * K


def mu_power(K, m, p):
    return p[0] * np.power(np.maximum(K, 1e-9), p[1])


def mu_uniform(K, m, p):
    K = np.maximum(K, 1e-9)
    return p[0] * K * (1.0 - np.power(1.0 - 1.0 / np.maximum(K, 1.0 + 1e-9), m))


def mu_dirichlet(K, m, p):
    s, a = p[0], np.exp(p[1])          # alpha > 0 by parameterisation
    K = np.maximum(K, 1.0 + 1e-9)
    t = (gammaln((K - 1) * a + m) - gammaln((K - 1) * a)
         + gammaln(K * a) - gammaln(K * a + m))
    return s * K * (1.0 - np.exp(np.clip(t, -700, 0)))


def mu_dirichlet_fp(K, m, p):
    """Equation (2) plus spurious signatures proportional to flagged children."""
    return mu_dirichlet(K, m, p[:2]) + np.exp(p[2]) * m


def mu_uniform_fp(K, m, p):
    """The alpha -> infinity limit of mu_dirichlet_fp, with one parameter fewer.

    Equation (2) reduces to the uniform-occupancy form as alpha grows without
    bound, which is stated in THE MODEL above and holds at every m. At the
    applied sample size the occupancy factor is saturated (0.9998 at K = 108,
    m = 933), alpha carries no information, and the three-parameter fit's
    maximum sits on that boundary. This is the model those data select, and it
    belongs in the comparison so that the set is closed under the limits its own
    members take. Below m ~ 300 the factor is not saturated, alpha is estimable,
    and this model is a genuine restriction rather than a reparameterisation.
    """
    return mu_uniform(K, m, p[:1]) + np.exp(p[1]) * m


MODELS = {
    "linear":    (mu_linear,    [1.0],        ["s"]),
    "power":     (mu_power,     [1.0, 0.7],   ["a", "b"]),
    "uniform":   (mu_uniform,   [1.3],        ["s"]),
    "uniform_fp": (mu_uniform_fp, [0.5, -4.0], ["s", "log_c"]),
    "dirichlet": (mu_dirichlet, [1.3, 0.0],   ["s", "log_alpha"]),
    "dirichlet_fp": (mu_dirichlet_fp, [1.3, 0.0, -4.0],
                     ["s", "log_alpha", "log_c"]),
}


def nll(p, mu_f, K, m, D):
    mu = np.maximum(mu_f(K, m, p), 1e-12)
    return float(np.sum(mu - D * np.log(mu)))      # Poisson, up to log D!


def fit(mu_f, p0, K, m, D, quick=False):
    best = None
    for jitter in ([0.0] if quick else [0.0, 0.3, -0.3, 1.0]):
        start = [x + jitter * abs(x) + (0.1 if x == 0 else 0) * jitter for x in p0]
        r = minimize(nll, start, args=(mu_f, K, m, D), method="Nelder-Mead",
                     options={"maxiter": 20000, "xatol": 1e-8, "fatol": 1e-10})
        if best is None or r.fun < best.fun:
            best = r
    return best


def pearson_dispersion(mu, D, k):
    mu = np.maximum(mu, 1e-9)
    return float(np.sum((D - mu) ** 2 / mu) / (len(D) - k))


# ---------------------------------------------------------------- inversion

def invert(D_obs, m, mu_f, p, k_hi=1e6):
    """Solve E[D|K,m] = D_obs for K. Monotone in K, so brentq is safe."""
    f = lambda K: mu_f(np.array([K]), np.array([m]), p)[0] - D_obs
    if f(1.0) > 0:
        return float("nan")
    hi = 2.0
    while f(hi) < 0 and hi < k_hi:
        hi *= 2
    if hi >= k_hi:
        return float("inf")
    return brentq(f, 1.0, hi, xtol=1e-6)


def ceiling(m, mu_f, p):
    """The largest D the model can produce at this m (K -> infinity)."""
    return float(max(mu_f(np.array([10.0 ** e]), np.array([m]), p)[0]
                     for e in range(1, 8)))


def conditioning(D_obs, m, mu_f, p, frac=0.01):
    """
    Relative amplification: the proportional change in the inferred K per
    proportional change in the observed D. 1 means the correction is as
    precise as the count; 10 means a 10% error in D becomes 100% in K.
    """
    k0 = invert(D_obs, m, mu_f, p)
    k1 = invert(D_obs * (1 + frac), m, mu_f, p)
    if not np.isfinite(k0) or not np.isfinite(k1) or k0 <= 0:
        return float("inf")
    return abs((k1 - k0) / k0) / frac



# ------------------------------------------------- richness from multiplicities

def beta_binom_logpmf(x, m, a, b):
    return (gammaln(m + 1) - gammaln(x + 1) - gammaln(m - x + 1)
            + gammaln(a + x) + gammaln(b + m - x) - gammaln(a + b + m)
            + gammaln(a + b) - gammaln(a) - gammaln(b))


def richness_mle(counts, m, k_max=1e6):
    """
    Joint MLE of (K, alpha) from the multiplicities of the DETECTED classes.

    The same model as equation (2) read the other way round: class i is drawn
    by each of the m flagged children with probability q_i, and the shares are
    Dirichlet(alpha), so each marginal is Beta(alpha, (K-1)alpha) and each
    observed multiplicity is Beta-Binomial(m, alpha, (K-1)alpha). K unobserved
    classes contribute the zero cell. The full likelihood over the D observed
    classes, with K continuous through lgamma, is

      log L = lgamma(K+1) - lgamma(D+1) - lgamma(K-D+1)
              + sum_i log P(x_i) + (K - D) log P(0).

    This is the parametric counterpart of the Chao estimators, and it is the
    estimator the derivation implies rather than a separate assumption.
    """
    x = np.asarray([c for c in counts if c > 0], dtype=float)
    D = len(x)

    def negll(th):
        lk, la = th
        K = D + np.exp(lk)                       # K >= D by construction
        a = np.exp(la)
        b = (K - 1) * a
        lp = beta_binom_logpmf(x, m, a, b)
        lp0 = beta_binom_logpmf(0.0, m, a, b)
        ll = (gammaln(K + 1) - gammaln(D + 1) - gammaln(K - D + 1)
              + lp.sum() + (K - D) * lp0)
        return -ll if np.isfinite(ll) else 1e12

    best = None
    for lk0 in [-2.0, 0.0, 1.5, 3.0]:
        for la0 in [-3.0, -1.0, 0.0, 1.0]:
            r = minimize(negll, [lk0, la0], method="Nelder-Mead",
                         options={"maxiter": 5000, "fatol": 1e-9})
            if best is None or r.fun < best.fun:
                best = r
    K = D + math.exp(best.x[0])
    return K, math.exp(best.x[1]), -best.fun, D


def chao1(counts):
    """Chao1 with the bias-corrected form, for comparison."""
    c = [x for x in counts if x > 0]
    D = len(c)
    f1 = sum(1 for x in c if x == 1)
    f2 = sum(1 for x in c if x == 2)
    return D + f1 * (f1 - 1) / (2 * (f2 + 1))


STRAIN_RE = __import__("re").compile(r"^(MSV[A-Z]|unassigned)$")


def strain_of(header):
    for field in header.split("_"):
        if STRAIN_RE.match(field):
            return field
    return "unknown"


def real_multiplicities(path, tol=50):
    """
    Multiplicity of each detected event class in the 933-genome screen: how
    many children carry it. Event classes are the ones defined in
    scripts/17_recomb_events.py; only each row's best-ranked signature is
    used, which is that script's choice too.
    """
    rows = list(csv.reader(open(path)))
    hdr = rows[0]
    ip, iq, ibp = (hdr.index("P_ACCNUM"), hdr.index("Q_ACCNUM"),
                   hdr.index("breakpoints"))
    bin_c, exact_c = {}, {}
    m = 0
    for r in rows[1:]:
        cell = r[ibp].strip()
        ivs = []
        for part in cell.split("&"):
            a_, b_ = part.strip().split("-")
            ivs.append((int(a_) + int(b_)) / 2.0)
        if len(ivs) != 2:
            continue
        m += 1
        pair = tuple(sorted((strain_of(r[ip]), strain_of(r[iq]))))
        kb = pair + tuple(int(v // tol) for v in ivs)
        ke = pair + tuple(ivs)
        bin_c[kb] = bin_c.get(kb, 0) + 1
        exact_c[ke] = exact_c.get(ke, 0) + 1
    return {"bp_bin_50nt": list(bin_c.values()),
            "signature_exact": list(exact_c.values())}, m

# ---------------------------------------------------------------- data

def load_sim(path):
    out = []
    for r in csv.DictReader(open(path)):
        if int(r["pvals_approximated"]) != 0:
            continue
        out.append({
            "n": int(r["n"]), "rho": float(r["rho_per_site"]),
            "K": float(r["true_topology_changes"]),
            "m": float(r["triplets_used"]),
            **{c: float(r[col]) for c, col in CRITERIA.items()},
        })
    return out


def load_real(path):
    out = []
    for r in csv.DictReader(open(path)):
        if r["status"] != "ok":
            continue
        out.append({
            "n": int(r["n"]),
            "m": float(r["triplets_used"] or 0),
            "bp_bin_50nt": float(r["strain_pair_bp"]),
            "signature_exact": float(r["signature_exact"]),
        })
    return out


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim", required=True)
    ap.add_argument("--real", required=True)
    ap.add_argument("--real-full-m", type=float, default=933.0)
    ap.add_argument("--real-full", default="bp_bin_50nt=50,signature_exact=66")
    ap.add_argument("--real-triplets", default=None,
                    help="933-genome 3SEQ output, for the multiplicity view")
    ap.add_argument("--out", required=True)
    ap.add_argument("--boot", type=int, default=2000)
    a = ap.parse_args()

    sim = load_sim(a.sim)
    real = load_real(a.real)
    full = dict(kv.split("=") for kv in a.real_full.split(","))
    full = {k: float(v) for k, v in full.items()}
    print("simulation replicates kept: %d (of 160; one had approximated p-values)"
          % len(sim))
    print("true topology changes: %.0f to %.0f; flagged children m: %.0f to %.0f"
          % (min(r["K"] for r in sim), max(r["K"] for r in sim),
             min(r["m"] for r in sim), max(r["m"] for r in sim)))

    rows_fit, rows_pred, rows_inv, rows_rich = [], [], [], []
    fits = {}
    for crit in CRITERIA:
        K = np.array([r["K"] for r in sim])
        m = np.array([r["m"] for r in sim])
        D = np.array([r[crit] for r in sim])
        keep = K > 0                      # K = 0 carries no information on loss
        print("\n=== %s   (%d replicates with K > 0)" % (crit, keep.sum()))
        for name, (mu_f, p0, pn) in MODELS.items():
            r = fit(mu_f, p0, K[keep], m[keep], D[keep])
            mu = mu_f(K[keep], m[keep], r.x)
            k = len(p0)
            aic = 2 * r.fun + 2 * k        # nll is up to a constant: AIC is
            disp = pearson_dispersion(mu, D[keep], k)
            fits[(crit, name)] = r.x
            rows_fit.append({"criterion": crit, "model": name,
                             "params": ";".join("%s=%.4g" % (a_, b_)
                                                for a_, b_ in zip(pn, r.x)),
                             "nll": round(float(r.fun), 2),
                             "aic_up_to_constant": round(aic, 2),
                             "pearson_dispersion": round(disp, 2),
                             "n_replicates": int(keep.sum())})
            print("  %-10s %-28s nll %9.2f  AIC %9.2f  dispersion %5.2f"
                  % (name, rows_fit[-1]["params"], r.fun, aic, disp))

        # ---- validation 1: hold out the largest sample size
        tr = keep & (np.array([r["n"] for r in sim]) < 300)
        te = keep & (np.array([r["n"] for r in sim]) == 300)
        print("  held out n = 300 (%d replicates), fitted on n <= 200 (%d)"
              % (te.sum(), tr.sum()))
        for name, (mu_f, p0, pn) in MODELS.items():
            r = fit(mu_f, p0, K[tr], m[tr], D[tr])
            mu_te = mu_f(K[te], m[te], r.x)
            obs, pred = D[te], mu_te
            rmse = float(np.sqrt(np.mean((obs - pred) ** 2)))
            bias = float(np.mean(pred - obs))
            rel = float(np.mean(np.abs(pred - obs) / np.maximum(obs, 1)))
            rows_pred.append({"criterion": crit, "model": name,
                              "heldout": "n=300",
                              "params_trained": ";".join(
                                  "%s=%.4g" % (x, y) for x, y in zip(pn, r.x)),
                              "rmse": round(rmse, 2), "bias": round(bias, 2),
                              "mean_abs_rel_err": round(rel, 3)})
            print("    %-10s out-of-sample RMSE %7.2f  bias %+7.2f  "
                  "mean |rel err| %5.2f" % (name, rmse, bias, rel))

        # ---- validation 2: residuals by true-event decile, best model
        p = fits[(crit, "dirichlet")]
        mu = mu_dirichlet(K[keep], m[keep], p)
        order = np.argsort(K[keep])
        chunks = np.array_split(order, 5)
        print("  dirichlet residuals by true-event quintile:")
        for ch in chunks:
            print("     K %6.1f-%6.1f  observed %6.2f  predicted %6.2f"
                  % (K[keep][ch].min(), K[keep][ch].max(),
                     D[keep][ch].mean(), mu[ch].mean()))

        # ---- the correction applied to the real screen, under both of the
        #      models that survive the comparison
        D_obs = full[crit]
        for mdl in ["dirichlet", "dirichlet_fp"]:
            mu_f = MODELS[mdl][0]
            p = fits[(crit, mdl)]
            k_hat = invert(D_obs, a.real_full_m, mu_f, p)
            cap = ceiling(a.real_full_m, mu_f, p)
            cond = conditioning(D_obs, a.real_full_m, mu_f, p)
            boots = []
            rng = np.random.default_rng(3)
            Kk, mk, Dk = K[keep], m[keep], D[keep]
            for _ in range(a.boot):
                idx = rng.integers(0, len(Kk), len(Kk))
                rb = fit(mu_f, list(p), Kk[idx], mk[idx], Dk[idx], quick=True)
                kb = invert(D_obs, a.real_full_m, mu_f, rb.x)
                if np.isfinite(kb):
                    boots.append(kb)
            boots.sort()
            lo = boots[int(0.025 * len(boots))] if boots else float("nan")
            hi = boots[int(0.975 * len(boots)) - 1] if boots else float("nan")
            floor_term = (np.exp(p[2]) * a.real_full_m) if mdl == "dirichlet_fp" else 0.0
            rows_inv.append({"criterion": crit, "model": mdl,
                             "detected_933": D_obs, "m_933": a.real_full_m,
                             "K_hat": round(k_hat, 1),
                             "K_hat_lo95": round(lo, 1), "K_hat_hi95": round(hi, 1),
                             "compression": round(k_hat / D_obs, 2),
                             "model_ceiling_at_m": round(cap, 1),
                             "D_over_ceiling": round(D_obs / cap, 3),
                             "relative_amplification": round(cond, 2),
                             "splitting_factor_s": round(p[0], 3),
                             "alpha": round(math.exp(p[1]), 4),
                             "spurious_signatures_at_m": round(float(floor_term), 1),
                             "asymptote_target_s_times_K": round(p[0] * k_hat, 1)})
            print("  real screen (%s): D = %.0f at m = %.0f  ->  K = %.1f "
                  "(95%% %.1f-%.1f), compression %.2fx; spurious term %.1f"
                  % (mdl, D_obs, a.real_full_m, k_hat, lo, hi, k_hat / D_obs,
                     floor_term))
            print("     ceiling at this m = %.1f, D/ceiling = %.2f, "
                  "relative amplification %.2f" % (cap, D_obs / cap, cond))

        # ---- the same screen read as a richness problem, from multiplicities
        if a.real_triplets:
            mult, m_real = real_multiplicities(a.real_triplets)
            v = sorted(mult[crit], reverse=True)
            K_mle, alpha_mle, ll, Dv = richness_mle(v, m_real)
            print("  multiplicities (m = %d): %d classes, largest %s, "
                  "%d singletons, %d doubletons"
                  % (m_real, Dv, v[:4], sum(1 for x in v if x == 1),
                     sum(1 for x in v if x == 2)))
            print("     Chao1 = %.1f;  beta-binomial MLE K = %.3g, alpha = %.4g"
                  % (chao1(v), K_mle, alpha_mle))
            rows_rich.append({"criterion": crit, "m": m_real, "observed": Dv,
                              "singletons": sum(1 for x in v if x == 1),
                              "doubletons": sum(1 for x in v if x == 2),
                              "chao1": round(chao1(v), 1),
                              "beta_binomial_K": "%.4g" % K_mle,
                              "beta_binomial_alpha": "%.4g" % alpha_mle,
                              "identifiable": "no" if (K_mle > 1e4 or alpha_mle < 1e-3)
                              else "yes"})

    # ---- validation 3: the real re-detection curve
    #
    # n = 96 is excluded: that screen is the farthest-point diverse panel of
    # notes/02, not a random draw of 96 genomes, and notes/16's correction
    # records that it behaves like a much larger sample. Including it would
    # be comparing a different sampling design.
    curve_rows = []
    for crit in CRITERIA:
        p_sim = fits[(crit, "dirichlet")]
        by = {}
        for r in real:
            if r["n"] == 96:
                continue
            by.setdefault(r["n"], []).append(r)
        obs_n = sorted(by)
        obs_m = np.array([np.mean([x["m"] for x in by[n]]) for n in obs_n])
        obs_D = np.array([np.mean([x[crit] for x in by[n]]) for n in obs_n])

        def negll(th, s_fixed):
            K_, la = math.exp(th[0]), th[1]
            mu = mu_dirichlet(np.full_like(obs_m, K_), obs_m, [s_fixed, la])
            mu = np.maximum(mu, 1e-9)
            return float(np.sum(mu - obs_D * np.log(mu)))

        best = None
        for k0 in [3.0, 4.0, 5.0, 6.0]:
            for la0 in [-3.0, -1.5, 0.0]:
                r = minimize(negll, [k0, la0], args=(p_sim[0],),
                             method="Nelder-Mead",
                             options={"maxiter": 20000, "fatol": 1e-10})
                if best is None or r.fun < best.fun:
                    best = r
        K_real, alpha_real = math.exp(best.x[0]), math.exp(best.x[1])
        pred = mu_dirichlet(np.full_like(obs_m, K_real), obs_m,
                            [p_sim[0], best.x[1]])
        print("\nreal re-detection curve, %s: %d sample sizes, n = 96 excluded"
              % (crit, len(obs_n)))
        print("   fitted K = %.1f, alpha = %.4g (s held at the simulation's "
              "%.3f); extrapolated to m = 933: %.1f"
              % (K_real, alpha_real, p_sim[0],
                 mu_dirichlet(np.array([K_real]), np.array([933.0]),
                              [p_sim[0], best.x[1]])[0]))
        for i, n in enumerate(obs_n):
            print("     n %4d  m %6.1f  observed %6.2f  predicted %6.2f"
                  % (n, obs_m[i], obs_D[i], pred[i]))
            curve_rows.append({"criterion": crit, "n": n,
                               "m_mean": round(float(obs_m[i]), 1),
                               "observed_mean": round(float(obs_D[i]), 2),
                               "predicted": round(float(pred[i]), 2),
                               "K_fitted_real_curve": round(K_real, 1),
                               "alpha_fitted_real_curve": round(alpha_real, 4),
                               "s_from_simulation": round(p_sim[0], 3)})

    for nm, rows in [("fits", rows_fit), ("heldout", rows_pred),
                     ("inversion", rows_inv), ("real_curve", curve_rows),
                     ("richness", rows_rich)]:
        if not rows:
            continue
        path = "%s_%s.csv" % (a.out, nm)
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print("wrote %s" % path)


if __name__ == "__main__":
    main()


# ------------------------------------------------ the growing-pool variant
#
# Everything above conditions on K, the number of events in the ancestry of
# the sample in hand. On a rarefaction curve that is wrong: a bigger sample
# has a bigger ancestry, so the pool of detectable events grows with it. For
# the coalescent with recombination the expected number of recombination
# events in a sample's history scales with total branch length, which is
# H_{n-1} = sum_{i=1}^{n-1} 1/i (Hudson & Kaplan 1985), so
#
#   K(m) = kappa * H_m,
#   E[D | m] = s * K(m) * [ 1 - B(a, (K(m)-1)a + m) / B(a, (K(m)-1)a) ]  (3)
#
# with kappa the events per unit of coalescent branch length. (3) has two
# free parameters against a whole rarefaction curve and, unlike the
# fixed-pool form, it does not assume the quantity being estimated is
# constant along the curve.

def harmonic(m):
    m = np.asarray(m, dtype=float)
    return np.array([float(np.sum(1.0 / np.arange(1, max(int(x), 2))))
                     for x in m])


def mu_growing(m, p):
    kappa, a = math.exp(p[0]), math.exp(p[1])
    K = np.maximum(kappa * harmonic(m), 1.0 + 1e-9)
    t = (gammaln((K - 1) * a + m) - gammaln((K - 1) * a)
         + gammaln(K * a) - gammaln(K * a + m))
    return p[2] * K * (1.0 - np.exp(np.clip(t, -700, 0)))
