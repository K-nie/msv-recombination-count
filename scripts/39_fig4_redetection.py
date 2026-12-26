#!/usr/bin/env python3
"""
Figure 4: the real re-detection curve with fixed-pool and growing-pool fits.
Replaces recomb_saturation.png (not overwritten); no asymptote is drawn or
annotated, because under the growing-pool model the event pool has none.

    python3 scripts/39_fig4_redetection.py [project_root]

Draws, per event criterion:
  * 20 random sub-samples at each of eight sizes (n = 50 ... 700) from
    recomb_subsample_screen.csv: faint points are single draws, solid points
    are the mean with +-1 SD, plotted at the mean number of flagged children m.
  * the n = 96 farthest-point diverse panel as an OPEN symbol, excluded from
    both fits (it is a selected set, not a random draw; see notes/19).
  * the full 933-genome screen (50 binned classes, 66 exact signatures; the
    `observed_max` of recomb_saturation_fits.csv) as a filled diamond, not
    used in the fits.
  * the growing-pool fit (equation 3 of scripts/27, parameters from
    growing_pool_real_curve.csv, evaluated on a dense grid with scripts/27's
    own mu_growing, checked against the tabulated predictions).
  * the fixed-pool fit, drawn as straight segments through the eight
    tabulated predictions of detection_correction_real_curve.csv. Its fitted
    K is ~1e11 with alpha ~ 0 (a degenerate fit, see notes/22), so it cannot
    be evaluated on a grid from the rounded table parameters.
Pearson chi-square is recomputed here from the tables, sum (O-P)^2/P over the
eight sizes, and must match notes/22 (1.18 and 0.88 for the growing pool).
Outputs: results/figures/fig4_redetection.png/.pdf,
         results/tables/fig4_redetection_check.csv
"""
import importlib.util, math, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.abspath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
T = os.path.join(root, "results", "tables")
spec = importlib.util.spec_from_file_location("dc", os.path.join(root, "scripts", "27_detection_correction.py"))
dc = importlib.util.module_from_spec(spec); spec.loader.exec_module(dc)

sub = pd.read_csv(os.path.join(T, "recomb_subsample_screen.csv"))
gp = pd.read_csv(os.path.join(T, "growing_pool_real_curve.csv"))
fx = pd.read_csv(os.path.join(T, "detection_correction_real_curve.csv"))
sat = pd.read_csv(os.path.join(T, "recomb_saturation_fits.csv"))
assert (sub.status == "ok").all()
CRIT = {"signature_exact": ("signature_exact", "exact signature", "signature_exact"),
        "bp_bin_50nt": ("strain_pair_bp", "50-nt breakpoint class", "strain_pair_bp")}
full_obs = {c: float(sat[(sat.curve == "re-detection") & (sat.criterion == k)].observed_max.iloc[0])
            for c, k in [("signature_exact", "signature_exact"), ("bp_bin_50nt", "strain_pair_bp")]}
assert full_obs == {"signature_exact": 66.0, "bp_bin_50nt": 50.0}, full_obs

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
GROW, FIX, DATA = "#009E73", "#D55E00", "#222222"
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw=dict(wspace=0.22))
checks = []
for ax, crit, panel in zip(axs, ["signature_exact", "bp_bin_50nt"], "ab"):
    col, nice, _ = CRIT[crit]
    rs = sub[(sub.n != 96)]
    g = rs.groupby("n")
    m_mean = g.triplets_used.mean(); mean = g[col].mean(); sd = g[col].std(ddof=1)
    # faint single draws
    ax.scatter(rs.triplets_used, rs[col], s=4, color=DATA, alpha=0.18, linewidths=0, zorder=1)
    # fits
    G = gp[(gp.criterion == crit)].copy()
    G = G.reset_index(drop=True)
    kappa, alpha, s = float(G.kappa[0]), float(G.alpha[0]), float(G.s[0])
    p = [math.log(kappa), math.log(alpha), s]
    mgrid = np.unique(np.round(np.geomspace(40, 1000, 90)).astype(int)).astype(float)
    curve = dc.mu_growing(mgrid, p)
    tab = G.set_index("n").predicted
    chk_m = dc.mu_growing(G.m_mean.values.astype(float), p)
    dev = float(np.max(np.abs(chk_m - G.predicted.values)))
    checks.append(dict(check="growing-pool curve reproduces table predictions (max abs dev), " + crit,
                       value=dev, ok=dev < 0.1))
    assert dev < 0.1, dev
    F = fx[fx.criterion == crit]
    O = G.dropna(subset=["observed_mean"])
    chi_g = float(((O.observed_mean - O.predicted) ** 2 / O.predicted).sum())
    chi_f = float(((F.observed_mean - F.predicted) ** 2 / F.predicted).sum())
    want_g = {"signature_exact": 1.18, "bp_bin_50nt": 0.88}[crit]
    checks.append(dict(check="growing-pool Pearson chi2 matches notes/22, " + crit, value=chi_g,
                       ok=abs(chi_g - want_g) < 0.01)); assert abs(chi_g - want_g) < 0.01
    ax.plot(F.m_mean, F.predicted, color=FIX, lw=1.4, ls="--", zorder=2,
            label="fixed pool (χ² = %.2f)" % chi_f)
    ax.plot(mgrid, curve, color=GROW, lw=1.6, zorder=2,
            label="growing pool, K(m) = κ·H$_m$ (χ² = %.2f)" % chi_g)
    ax.errorbar(m_mean, mean, yerr=sd, fmt="o", ms=3.6, color=DATA, ecolor=DATA, elinewidth=0.7,
                capsize=1.5, zorder=4, label="mean ± SD of 20 random draws")
    d96 = sub[sub.n == 96]
    ax.scatter(d96.triplets_used, d96[col], s=26, facecolor="white", edgecolor=DATA, lw=1.0,
               zorder=5, label="n = 96 farthest-point panel (not in fits)")
    ax.scatter([933], [full_obs[crit]], marker="D", s=26, color=DATA, zorder=5,
               label="full screen, n = 933 (not in fits)")
    ax.set_xscale("log"); ax.set_xlim(38, 1150)
    ax.set_xticks([50, 100, 200, 400, 700]); ax.set_xticklabels(["50", "100", "200", "400", "700"])
    ax.set_xlabel("children flagged by the screen, m")
    ax.set_ylim(0, max(80, rs[col].max() * 1.15))
    ax.set_title("event = " + nice, fontsize=7.5, pad=4)
    ax.tick_params(length=2.5)
    ax.text(-0.14 if panel == "a" else -0.12, 1.08, panel, transform=ax.transAxes, fontsize=10, fontweight="bold")
    if panel == "a":
        ax.set_ylabel("distinct events detected")
    ax.legend(loc="upper left", fontsize=6.0, handlelength=2.0, borderaxespad=0.1, labelspacing=0.35)
fig.subplots_adjust(left=0.075, right=0.985, top=0.9, bottom=0.14)
out = os.path.join(root, "results", "figures", "fig4_redetection")
os.makedirs(os.path.dirname(out), exist_ok=True)
fig.savefig(out + ".png", dpi=400, facecolor="white"); fig.savefig(out + ".pdf", facecolor="white")
pd.DataFrame(checks).to_csv(os.path.join(T, "fig4_redetection_check.csv"), index=False)
print(pd.DataFrame(checks).to_string())
print("versions: numpy", np.__version__, "pandas", pd.__version__, "matplotlib", matplotlib.__version__)
