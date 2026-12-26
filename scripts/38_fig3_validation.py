#!/usr/bin/env python3
"""
Figure 3: validation on fresh simulated screens (n = 100, 15 replicates at
three recombination densities), not used to fit the models of Figure 2.

    python3 scripts/38_fig3_validation.py [project_root]

Top row     estimate against the true number of topology changes K, one panel
            per event criterion, log-log, y = x drawn. Series: raw count of
            distinct signatures, Chao1, and the occupancy inversion (Dirichlet,
            and Dirichlet + spurious signatures).
Bottom row  the same estimates divided by K, so the low-density overshoot
            (K below about 10) is on the page, not cropped.

Inputs: results/tables/detection_validation_estimators.csv  (observed, Chao1,
        Dirichlet inversion), detection_validation_estimators_fp.csv
        (Dirichlet + spurious inversion), detection_validation_n100.csv
        (true events, replicate manifest).
Outputs: results/figures/fig3_validation.png/.pdf,
         results/tables/fig3_validation_summary.csv
One fp inversion is NaN (the model has no solution at that D, m); it is
plotted as an open cross on the x-axis band, not dropped silently.
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.abspath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
T = os.path.join(root, "results", "tables")
est = pd.read_csv(os.path.join(T, "detection_validation_estimators.csv"))
fp = pd.read_csv(os.path.join(T, "detection_validation_estimators_fp.csv"))
man = pd.read_csv(os.path.join(T, "detection_validation_n100.csv"))

key = ["n", "rho_per_site", "replicate", "criterion"]
d = est.merge(fp[key + ["model"]].rename(columns={"model": "model_fp"}), on=key, how="left")
d["model_fp"] = pd.to_numeric(d["model_fp"], errors="coerce")
# source checks
assert len(d) == 30 and d.groupby("criterion").size().eq(15).all()
chk = man.set_index(["rho_per_site", "replicate"])
d["K_manifest"] = [chk.loc[(r, k), "true_topology_changes"] for r, k in
                   zip(d.rho_per_site, d.replicate)]
assert (d.K_manifest == d.true_topology_changes).all()
for crit, col in [("signature_exact", "detected_bp_exact"), ("bp_bin_50nt", "detected_bp_bin")]:
    dd = d[d.criterion == crit].set_index(["rho_per_site", "replicate"])
    m2 = chk.loc[dd.index, col]
    assert (dd.observed.values == m2.values).all(), crit
print("manifest checks passed: K and observed counts agree across the three tables")

SER = [("observed", "raw distinct count", "#999999", "o"),
       ("chao1", "Chao1", "#E69F00", "s"),
       ("model", "occupancy inversion (Dirichlet)", "#009E73", "^"),
       ("model_fp", "inversion + spurious signatures", "#D55E00", "D")]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False})
fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.6), sharex=True,
                        gridspec_kw=dict(hspace=0.28, wspace=0.24, height_ratios=[1.15, 1]))
titles = {"signature_exact": "event = exact signature", "bp_bin_50nt": "event = 50-nt breakpoint class"}
rows = []
for j, crit in enumerate(["signature_exact", "bp_bin_50nt"]):
    s = d[d.criterion == crit]
    K = s.true_topology_changes.values.astype(float)
    ax, bx = axs[0, j], axs[1, j]
    ax.plot([4, 300], [4, 300], color="#555555", lw=0.6, zorder=1)
    bx.axhline(1, color="#555555", lw=0.6, zorder=1)
    for col, lab, c, mk in SER:
        y = s[col].values.astype(float)
        ok = np.isfinite(y)
        ax.scatter(K[ok], y[ok], s=13, color=c, marker=mk, alpha=0.85, linewidths=0,
                   label=lab, zorder=3)
        bx.scatter(K[ok], y[ok] / K[ok], s=13, color=c, marker=mk, alpha=0.85, linewidths=0, zorder=3)
        if (~ok).any():
            ax.scatter(K[~ok], np.full((~ok).sum(), 3.0), s=22, color=c, marker="x", lw=0.9, zorder=4)
            bx.scatter(K[~ok], np.full((~ok).sum(), 0.075), s=22, color=c, marker="x", lw=0.9, zorder=4)
        for lo, hi, nm in [(0, 12, "K<=12"), (12, 1e9, "K>12")]:
            sel = ok & (K > lo) & (K <= hi)
            if sel.any():
                rows.append(dict(criterion=crit, series=lab, subset=nm, n=int(sel.sum()),
                                 median_ratio=float(np.median(y[sel] / K[sel])),
                                 min_ratio=float((y[sel] / K[sel]).min()),
                                 max_ratio=float((y[sel] / K[sel]).max())))
    ax.set_xscale("log"); ax.set_yscale("log"); bx.set_yscale("log")
    ax.set_ylim(2.6, 600); ax.set_xlim(5, 250)
    bx.set_ylim(0.06, 14)
    bx.set_yticks([0.1, 0.25, 0.5, 1, 2, 4, 8]); bx.set_yticklabels(["0.1", "0.25", "0.5", "1", "2", "4", "8"])
    ax.set_title(titles[crit], fontsize=7.5, pad=4)
    bx.set_xlabel("true topology changes, K")
    if j == 0:
        ax.set_ylabel("estimated number of events")
        bx.set_ylabel("estimate / K")
    bx.axvline(10, color="#999999", lw=0.5, ls=":")
fig.text(0.005, 0.975, "a", fontsize=10, fontweight="bold", va="top")
fig.text(0.005, 0.50, "b", fontsize=10, fontweight="bold", va="top")
axs[1, 0].text(10.6, 10.5, "K = 10", fontsize=6, color="#777777", va="top")
axs[1, 0].text(0.99, 0.03, "\u00d7 = inversion has no solution", transform=axs[1, 0].transAxes,
               fontsize=6, ha="right", color="#D55E00")
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=4, fontsize=6.5, bbox_to_anchor=(0.5, -0.01),
           columnspacing=1.3, handletextpad=0.3)
fig.subplots_adjust(left=0.08, right=0.985, top=0.93, bottom=0.12)
out = os.path.join(root, "results", "figures", "fig3_validation")
os.makedirs(os.path.dirname(out), exist_ok=True)
fig.savefig(out + ".png", dpi=400, facecolor="white"); fig.savefig(out + ".pdf", facecolor="white")
sm = pd.DataFrame(rows); sm.to_csv(os.path.join(T, "fig3_validation_summary.csv"), index=False)
print(sm.round(2).to_string())
print("versions: numpy", np.__version__, "pandas", pd.__version__, "matplotlib", matplotlib.__version__)
