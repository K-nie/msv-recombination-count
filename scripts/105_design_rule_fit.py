#!/usr/bin/env python3
"""
Per-n scoring and the sample-size rule, rebuilt the way the first attempt
(scripts/85) should have been: one detection fit per sample size, fitted on the
training draws only, then tested once on the held-out draws.

The first attempt failed because a single fit of equation (2) across sample
sizes is biased by n (notes/30 section 3). Here n = 100, 200 and 400 each get
their own fit of equation (2) with the spurious term (scripts/27, model
dirichlet_fp), on the training draws of results/tables/design_rule_split.csv.

Per n and per side it reports, from the fit of that n:
  recovery      estimated over recorded events, geometric mean and range
  coverage      the share of screens whose 95% interval contains the recorded
                count. The interval is the quasi-Poisson predictive band of the
                training fit, inverted at the screen's own detected count.
  precision     the half-width of that interval as a fraction of the estimate,
                which is what a sample-size rule has to promise.

Outputs (all new files):
  results/tables/design_rule_v2_fits.csv        one row per n: fitted parameters
  results/tables/design_rule_v2_screens.csv     one row per screen: estimate, interval
  results/tables/design_rule_v2_summary.csv     per n and side: recovery, coverage, precision

    python scripts/105_design_rule_fit.py
"""
import csv, importlib.util
from pathlib import Path
import numpy as np

HERE = Path("scripts")
def _load(n, f):
    sp = importlib.util.spec_from_file_location(n, HERE / f)
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
s27 = _load("s27", "27_detection_correction.py")
mu_f, p0, pn = s27.MODELS["dirichlet_fp"]

split = {r["draw"]: r["side"] for r in csv.DictReader(open("results/tables/design_rule_split.csv"))}
rows = [r for r in csv.DictReader(open("results/tables/design_rule_n_truth.csv"))
        if r["status"] == "ok" and int(r["pvals_approximated"]) == 0]
for r in rows:
    r["side"] = split[r["draw"]]
    r["K"] = float(r["true_topology_changes"]); r["m"] = float(r["triplets_used"])
    r["D"] = float(r["detected_bp_exact"])

fits, screens = [], []
for sc in ("n100", "n200", "n400"):
    g = [r for r in rows if r["scenario"] == sc]
    tr = [r for r in g if r["side"] == "train"]
    K = np.array([r["K"] for r in tr]); m = np.array([r["m"] for r in tr]); D = np.array([r["D"] for r in tr])
    keep = K > 0
    p = s27.fit(mu_f, p0, K[keep], m[keep], D[keep]).x
    mu = np.maximum(mu_f(K[keep], m[keep], p), 1e-9)
    phi = float(np.sum((D[keep] - mu) ** 2 / mu) / (keep.sum() - len(p)))   # quasi-Poisson dispersion
    fits.append({"scenario": sc, "n": int(g[0]["n"]), "train_screens": int(keep.sum()),
                 **{k: round(float(v), 4) for k, v in zip(pn, p)}, "dispersion_phi": round(phi, 3)})
    m_typ = float(np.median(m))
    for r in g:
        khat = s27.invert(r["D"], r["m"], mu_f, p)
        # 95% interval: the detected counts the fit would call consistent with this screen,
        # inverted. D +/- 1.96 sqrt(phi mu) at the estimate, then back through the curve.
        mu_hat = max(float(mu_f(np.array([khat]), np.array([r["m"]]), p)[0]), 1e-9)
        half = 1.96 * np.sqrt(phi * mu_hat)
        # invert() is undefined below the curve's value at K = 1; floor there.
        lo = s27.invert(max(r["D"] - half, 1e-9), r["m"], mu_f, p)
        hi = s27.invert(r["D"] + half, r["m"], mu_f, p)
        lo = 1.0 if not np.isfinite(lo) else lo
        screens.append({"tag": r["tag"], "scenario": sc, "draw": r["draw"], "side": r["side"],
                        "K_true": r["K"], "D": r["D"], "m": r["m"],
                        "K_hat": round(khat, 2), "K_lo": round(lo, 2), "K_hi": round(hi, 2),
                        "ratio": round(khat / r["K"], 4) if r["K"] > 0 else "",
                        "covered": int(lo <= r["K"] <= hi) if r["K"] > 0 else "",
                        "half_width_frac": round((hi - lo) / 2 / khat, 4) if khat > 0 else ""})

summary = []
for sc in ("n100", "n200", "n400"):
    for side in ("train", "validate"):
        g = [s for s in screens if s["scenario"] == sc and s["side"] == side and s["ratio"] != ""]
        rat = np.array([s["ratio"] for s in g], float)
        hw = np.array([s["half_width_frac"] for s in g], float)
        summary.append({"scenario": sc, "side": side, "screens": len(g),
                        "K_true_median": float(np.median([s["K_true"] for s in g])),
                        "geo_mean_ratio": round(float(np.exp(np.mean(np.log(rat)))), 3),
                        "min_ratio": round(float(rat.min()), 3), "max_ratio": round(float(rat.max()), 3),
                        "coverage": "%d/%d" % (sum(s["covered"] for s in g), len(g)),
                        "coverage_frac": round(sum(s["covered"] for s in g) / len(g), 3),
                        "median_half_width_frac": round(float(np.median(hw)), 3)})

for name, data in (("fits", fits), ("screens", screens), ("summary", summary)):
    path = "results/tables/design_rule_v2_%s.csv" % name
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(data[0])); w.writeheader(); w.writerows(data)
    print("wrote", path)
print()
for f in fits: print(f)
print()
for s in summary: print(s)
