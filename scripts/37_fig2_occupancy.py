#!/usr/bin/env python3
"""
Figure 2: the occupancy model against known truth.

    python3 scripts/37_fig2_occupancy.py [project_root] [criterion]

    criterion: signature_exact (default) or bp_bin_50nt

Panel a  Detected distinct signatures against the TRUE number of topology
         changes K (the x of scripts/27, `true_topology_changes`), one facet
         per simulated sample size n, with the five fitted models of
         detection_correction_fits.csv drawn at that n's median m. The models
         depend on m (children flagged), which varies by replicate, so a
         single curve per facet is a summary; points keep their own m.
Panel b  Out-of-sample prediction: the models trained on n <= 200 (parameters
         from detection_correction_heldout.csv) predicting the 40 held-out
         n = 300 replicates, predicted against observed.

Inputs (tables only, plus the model definitions of scripts/27):
    results/tables/recomb_sim_truth.csv
    results/tables/detection_correction_fits.csv
    results/tables/detection_correction_heldout.csv
Outputs:
    results/figures/fig2_occupancy_<criterion>.png/.pdf
    results/tables/fig2_occupancy_<criterion>_check.csv

Checks run before drawing: the replicate counts and the held-out RMSE and
bias recomputed here must reproduce the stored tables.
"""
import importlib.util
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.abspath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
crit = sys.argv[2] if len(sys.argv) > 2 else "signature_exact"
assert crit in ("signature_exact", "bp_bin_50nt")
SIMCOL = {"signature_exact": "detected_bp_exact", "bp_bin_50nt": "detected_bp_bin"}[crit]

spec = importlib.util.spec_from_file_location(
    "detcorr", os.path.join(root, "scripts", "27_detection_correction.py"))
dc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dc)

T = os.path.join(root, "results", "tables")
sim = pd.read_csv(os.path.join(T, "recomb_sim_truth.csv"))
fits = pd.read_csv(os.path.join(T, "detection_correction_fits.csv"))
held = pd.read_csv(os.path.join(T, "detection_correction_heldout.csv"))

# Same selection as scripts/27: exact p-values only, then K > 0.
sim = sim[sim.pvals_approximated == 0].copy()
sim["K"] = sim.true_topology_changes.astype(float)
sim["m"] = sim.triplets_used.astype(float)
sim["D"] = sim[SIMCOL].astype(float)
kept = sim[sim.K > 0].copy()

checks = []
def check(name, got, want, tol=0):
    ok = abs(got - want) <= tol
    checks.append(dict(check=name, got=got, table=want, ok=ok))
    assert ok, (name, got, want)

nrep_table = int(fits[fits.criterion == crit].n_replicates.iloc[0])
check("replicates with K > 0 equal fits table", len(kept), nrep_table)
check("held-out n=300 replicates", int((kept.n == 300).sum()), 40)

def parse(s):
    return [float(kv.split("=")[1]) for kv in s.split(";")]

MODEL_ORDER = ["linear", "power", "uniform", "dirichlet", "dirichlet_fp"]
LABEL = {"linear": "linear (no loss)", "power": "power law",
         "uniform": "occupancy, even clades", "dirichlet": "occupancy, Dirichlet clades",
         "dirichlet_fp": "Dirichlet + spurious signatures"}
# Okabe-Ito, colour-blind safe; line style doubles the colour.
COL = {"linear": "#E69F00", "power": "#CC79A7", "uniform": "#56B4E9",
       "dirichlet": "#009E73", "dirichlet_fp": "#D55E00"}
LS = {"linear": ":", "power": "-.", "uniform": "--", "dirichlet": "-", "dirichlet_fp": "-"}
LW = {"linear": 1.2, "power": 1.2, "uniform": 1.2, "dirichlet": 1.3, "dirichlet_fp": 1.8}

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "legend.frameon": False})

NS = sorted(kept.n.unique())
fig = plt.figure(figsize=(7.2, 5.6))
gs = fig.add_gridspec(2, len(NS), height_ratios=[1, 1.05], hspace=0.5, wspace=0.28)

# ---------------------------------------------------------------- panel a
NCOL = {50: "#999999", 100: "#56B4E9", 200: "#0072B2", 300: "#000000"}
kgrid = np.logspace(0, np.log10(kept.K.max() * 1.05), 200)
axes_a = []
for j, n in enumerate(NS):
    ax = fig.add_subplot(gs[0, j])
    axes_a.append(ax)
    sub = kept[kept.n == n]
    ax.scatter(sub.K, sub.D, s=7, color="#333333", alpha=0.65, linewidths=0, zorder=3)
    m_med = float(sub.m.median())
    for name in MODEL_ORDER:
        row = fits[(fits.criterion == crit) & (fits.model == name)].iloc[0]
        p = parse(row.params)
        mu = dc.MODELS[name][0](kgrid, np.full_like(kgrid, m_med), p)
        ax.plot(kgrid, mu, color=COL[name], ls=LS[name], lw=LW[name], zorder=2,
                label=LABEL[name])
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.8, 1000); ax.set_ylim(0.8, 300)
    ax.set_title("n = %d genomes\n(median m = %d flagged)" % (n, round(m_med)),
                 fontsize=7, pad=3)
    ax.set_xlabel("true topology changes, K")
    if j == 0:
        ax.set_ylabel("distinct signatures detected" if crit == "signature_exact"
                      else "distinct 50-nt breakpoint classes detected")
    ax.tick_params(length=2.5)


# ---------------------------------------------------------------- panel b
te = kept[kept.n == 300]
hr = held[held.criterion == crit].set_index("model")
axb = [fig.add_subplot(gs[1, 0:2]), fig.add_subplot(gs[1, 2:4])]
lim = max(te.D.max(), 1) * 1.15
ax = axb[0]
ax.plot([0, lim], [0, lim], color="#777777", lw=0.6, zorder=1)
for name in MODEL_ORDER:
    p = parse(hr.loc[name, "params_trained"])
    pred = dc.MODELS[name][0](te.K.values, te.m.values, p)
    obs = te.D.values
    check("held-out RMSE, %s" % name, round(float(np.sqrt(np.mean((obs - pred) ** 2))), 2),
          float(hr.loc[name, "rmse"]), 0.1)  # table params are rounded to 4 s.f.
    check("held-out bias, %s" % name, round(float(np.mean(pred - obs)), 2),
          float(hr.loc[name, "bias"]), 0.1)
    ax.scatter(obs, pred, s=8 if name != "dirichlet_fp" else 10, color=COL[name],
               alpha=0.8, linewidths=0, zorder=3 if name == "dirichlet_fp" else 2,
               label=LABEL[name])
ax.set_xlim(0, lim); ax.set_ylim(0, lim)
ax.set_xlabel("observed distinct signatures (n = 300)")
ax.set_ylabel("predicted from n ≤ 200 fit")
ax.set_aspect("equal")
ax.tick_params(length=2.5)

# panel b2: the stored error summary, so the numbers on the page are the table's
ax = axb[1]
y = np.arange(len(MODEL_ORDER))[::-1]
vals = [float(hr.loc[nm, "mean_abs_rel_err"]) for nm in MODEL_ORDER]
ax.barh(y, vals, color=[COL[nm] for nm in MODEL_ORDER], height=0.62)
for yi, v, nm in zip(y, vals, MODEL_ORDER):
    rm = float(hr.loc[nm, "rmse"]); bs = float(hr.loc[nm, "bias"])
    ax.text(v + 0.01, yi, "%.0f%%   RMSE %.1f, bias %+.1f" % (100 * v, rm, bs),
            va="center", fontsize=6.3)
ax.set_yticks(y); ax.set_yticklabels([LABEL[nm] for nm in MODEL_ORDER], fontsize=6.5)
ax.set_xlim(0, max(vals) * 2.6)
ax.set_xlabel("mean absolute relative error, held-out n = 300")
ax.tick_params(length=2.5)

h, l = axes_a[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=5, fontsize=6.3, handlelength=2.6,
           bbox_to_anchor=(0.5, -0.005), columnspacing=1.2)
fig.subplots_adjust(left=0.07, right=0.985, top=0.9, bottom=0.12)
for x, y, t in [(0.005, 0.975, "a"), (0.005, 0.52, "b"), (0.45, 0.52, "c")]:
    fig.text(x, y, t, fontsize=10, fontweight="bold", va="top")

out = os.path.join(root, "results", "figures", "fig2_occupancy_%s" % crit)
os.makedirs(os.path.dirname(out), exist_ok=True)
fig.savefig(out + ".png", dpi=400, facecolor="white")
fig.savefig(out + ".pdf", facecolor="white")
pd.DataFrame(checks).to_csv(os.path.join(T, "fig2_occupancy_%s_check.csv" % crit), index=False)
print(pd.DataFrame(checks).to_string())
print("versions: numpy", np.__version__, "pandas", pd.__version__,
      "matplotlib", matplotlib.__version__)
