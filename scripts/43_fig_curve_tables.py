#!/usr/bin/env python3
"""
Model-evaluation tables for the ggplot2 versions of Figures 2 and 4 (scripts 44 and 46).

    python3 scripts/43_fig_curve_tables.py [project_root]

The occupancy models live in scripts/27_detection_correction.py; this script evaluates them
(it does not re-implement them) so the R scripts only plot. Writes
    results/tables/fig2_curves.csv        criterion, n, model, K, mu   (fitted curves, at each n's median m)
    results/tables/fig2_points.csv        the K > 0 simulated replicates (n, K, m, D per criterion)
    results/tables/fig2_heldout_pred.csv  held-out n = 300 predictions, one row per replicate x model
    results/tables/fig4_growing_curve.csv growing-pool curve on a dense m grid, per criterion
Checks: held-out RMSE and bias recomputed here equal detection_correction_heldout.csv (within the
table's 4-s.f. parameter rounding); the growing-pool grid reproduces growing_pool_real_curve.csv.
"""
import importlib.util, math, os, sys
import numpy as np, pandas as pd

root = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.abspath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
T = os.path.join(root, "results", "tables")
spec = importlib.util.spec_from_file_location("dc", os.path.join(root, "scripts", "27_detection_correction.py"))
dc = importlib.util.module_from_spec(spec); spec.loader.exec_module(dc)
parse = lambda s: [float(kv.split("=")[1]) for kv in s.split(";")]
ORDER = ["linear", "power", "uniform", "dirichlet", "dirichlet_fp"]
SIMCOL = {"signature_exact": "detected_bp_exact", "bp_bin_50nt": "detected_bp_bin"}

sim = pd.read_csv(os.path.join(T, "recomb_sim_truth.csv"))
sim = sim[sim.pvals_approximated == 0].copy()
sim["K"] = sim.true_topology_changes.astype(float); sim["m"] = sim.triplets_used.astype(float)
kept = sim[sim.K > 0]
fits = pd.read_csv(os.path.join(T, "detection_correction_fits.csv"))
held = pd.read_csv(os.path.join(T, "detection_correction_heldout.csv"))

pts, curves, hp = [], [], []
kgrid = np.logspace(0, np.log10(kept.K.max() * 1.05), 200)
for crit, col in SIMCOL.items():
    k = kept.assign(criterion=crit, D=kept[col].astype(float))
    pts.append(k[["criterion", "n", "K", "m", "D"]])
    for n, g in k.groupby("n"):
        mmed = float(g.m.median())
        for name in ORDER:
            p = parse(fits[(fits.criterion == crit) & (fits.model == name)].params.iloc[0])
            mu = dc.MODELS[name][0](kgrid, np.full_like(kgrid, mmed), p)
            curves.append(pd.DataFrame(dict(criterion=crit, n=n, m_median=mmed, model=name, K=kgrid, mu=mu)))
    te = k[k.n == 300]
    for name in ORDER:
        row = held[(held.criterion == crit) & (held.model == name)].iloc[0]
        pred = dc.MODELS[name][0](te.K.values, te.m.values, parse(row.params_trained))
        rmse = float(np.sqrt(np.mean((te.D.values - pred) ** 2))); bias = float(np.mean(pred - te.D.values))
        assert abs(rmse - row.rmse) < 0.1 and abs(bias - row.bias) < 0.1, (crit, name, rmse, bias)
        hp.append(pd.DataFrame(dict(criterion=crit, model=name, K=te.K.values, m=te.m.values,
                                    observed=te.D.values, predicted=pred)))
pd.concat(pts).to_csv(os.path.join(T, "fig2_points.csv"), index=False)
pd.concat(curves).to_csv(os.path.join(T, "fig2_curves.csv"), index=False)
pd.concat(hp).to_csv(os.path.join(T, "fig2_heldout_pred.csv"), index=False)

gp = pd.read_csv(os.path.join(T, "growing_pool_real_curve.csv"))
rows = []
mgrid = np.unique(np.round(np.geomspace(40, 1000, 120)).astype(int)).astype(float)
for crit in ["signature_exact", "bp_bin_50nt"]:
    G = gp[gp.criterion == crit].reset_index(drop=True)
    p = [math.log(float(G.kappa[0])), math.log(float(G.alpha[0])), float(G.s[0])]
    dev = np.max(np.abs(dc.mu_growing(G.m_mean.values.astype(float), p) - G.predicted.values))
    assert dev < 0.1, dev
    rows.append(pd.DataFrame(dict(criterion=crit, m=mgrid, mu=dc.mu_growing(mgrid, p))))
pd.concat(rows).to_csv(os.path.join(T, "fig4_growing_curve.csv"), index=False)
print("tables written; checks passed")
