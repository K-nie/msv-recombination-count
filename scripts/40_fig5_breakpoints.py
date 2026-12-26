#!/usr/bin/env python3
"""
Figure 5: where the detected breakpoints fall along the MSV genome.
Replaces recombination_breakpoints.png, which carries the withdrawn
"44% of breakpoints / 7x" claim and is not reused.

    python3 scripts/40_fig5_breakpoints.py [project_root] [criterion]
        criterion: signature_exact (default) or bp_bin_50nt

Panel a  Histogram (50-column bins over the 2,778-column alignment) of the
         breakpoint midpoints of the DISTINCT events of the 933-genome screen
         (two per event), with the four region boundaries shaded and the two
         null expectations drawn as step lines on the same bins: length
         (every column equally likely) and informative sites (a column's
         weight is 1 if parsimony-informative, the usual definition of
         scripts/26). The fold enrichment of the SIR against each null is
         read from sir_enrichment.csv.
Panel b  Boundary sweep: SIR enrichment against the length null when the SIR
         boundary is moved by -25 ... +25 nt each side (sir_enrichment_
         boundary_sweep.csv), with cluster-bootstrap 95% intervals.

Events and breakpoints are rebuilt from the per-child 3SEQ output with
scripts/26's own functions (read_triplets, collapse); every count used for
the figure is checked against sir_enrichment.csv before drawing.

Inputs: results/recombination_full/msv933_3seq_triplets.csv,
        data/processed/msv_935.aln.fasta, results/tables/sir_enrichment.csv,
        results/tables/sir_enrichment_boundary_sweep.csv
Outputs: results/figures/fig5_breakpoints_<criterion>.png/.pdf,
         results/tables/fig5_breakpoints_<criterion>_bins.csv
"""
import importlib.util, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.abspath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
crit = sys.argv[2] if len(sys.argv) > 2 else "signature_exact"
assert crit in ("signature_exact", "bp_bin_50nt")
LEVEL = {"signature_exact": "signature_exact", "bp_bin_50nt": "strain_pair_bp"}[crit]  # scripts/26 names
T = os.path.join(root, "results", "tables")
spec = importlib.util.spec_from_file_location("sir", os.path.join(root, "scripts", "26_sir_enrichment.py"))
sir = importlib.util.module_from_spec(spec); spec.loader.exec_module(sir)
L = sir.L
REG = sir.REGIONS

recs = sir.read_triplets(os.path.join(root, "results", "recombination_full", "msv933_3seq_triplets.csv"))
assert len(recs) == 933
events = sir.collapse(recs, LEVEL)
mids = np.array([round((a + b) / 2) for e in events for a, b in e["signatures"][0]], dtype=float)
assert len(mids) == 2 * len(events)

st = pd.read_csv(os.path.join(T, "sir_enrichment.csv"))
row = st[(st.scope == "933_full") & (st.unit == LEVEL) & (st.placement == "midpoint")].iloc[0]
checks = []
def chk(name, got, want):
    checks.append((name, got, want)); assert abs(got - want) < 1e-6, (name, got, want)
chk("events", len(events), row.n_events)
chk("breakpoints", len(mids), row.n_breakpoints)
in_sir = sum(1 for m in mids if sir.region_of(int(m), REG) == "SIR")
chk("breakpoints in SIR", in_sir, row.sir_breakpoints)

# informative columns, same definition as scripts/26.informative_sites
seqs, cur = [], []
for line in open(os.path.join(root, "data", "processed", "msv_935.aln.fasta")):
    if line.startswith(">"):
        if cur: seqs.append("".join(cur)); cur = []
    else: cur.append(line.strip())
if cur: seqs.append("".join(cur))
arr = np.frombuffer("".join(seqs).upper().encode(), dtype="S1").reshape(len(seqs), -1)
assert arr.shape[1] == L
cnt = np.stack([(arr == b).sum(0) for b in [b"A", b"C", b"G", b"T"]], 1)
cs = np.sort(cnt, 1)[:, ::-1]
info = ((cnt > 0).sum(1) >= 2) & (cs[:, 1] >= 2)
ref, n_poly, n_info = sir.informative_sites(os.path.join(root, "data", "processed", "msv_935.aln.fasta"), REG)
sir_cols = np.arange(1230, 1403)
chk("informative columns in SIR", int(info[sir_cols - 1].sum()), ref["SIR"]["informative"])
chk("informative columns total", int(info.sum()), n_info)

BIN = 50
edges = np.arange(0, L + BIN, BIN)
hist, _ = np.histogram(mids, bins=edges)
col_idx = np.arange(1, L + 1)
len_w = np.histogram(col_idx, bins=edges)[0].astype(float)
inf_w = np.histogram(col_idx[info], bins=edges)[0].astype(float)
nb = len(mids)
exp_len = nb * len_w / len_w.sum(); exp_inf = nb * inf_w / inf_w.sum()
pd.DataFrame(dict(bin_lo=edges[:-1], bin_hi=edges[1:], observed=hist, expected_length=exp_len,
                  expected_informative=exp_inf)).to_csv(
    os.path.join(T, "fig5_breakpoints_%s_bins.csv" % crit), index=False)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
RCOL = {"capsid_side": "#DDEAF3", "SIR": "#F8D9B8", "rep_side": "#E4EFE4", "LIR_origin": "#EDE3F0"}
RLAB = {"capsid_side": "MP / CP", "SIR": "SIR", "rep_side": "Rep / RepA", "LIR_origin": "LIR + origin"}
fig = plt.figure(figsize=(7.2, 4.6))
gs = fig.add_gridspec(2, 1, height_ratios=[1.35, 1], hspace=0.5)
ax = fig.add_subplot(gs[0])
ymax = max(hist.max(), exp_len.max(), exp_inf.max()) * 1.32
for name, spans in REG.items():
    for a, b in spans:
        ax.axvspan(a - 1, b, color=RCOL[name], zorder=0, lw=0)
for name, spans in REG.items():
    a, b = max(spans, key=lambda s: s[1] - s[0])
    if name == "LIR_origin":
        ax.text(L - 6, ymax * 0.97, "LIR", ha="right", va="top", fontsize=6.5, color="#444444")
        ax.text(6, ymax * 0.97, "LIR", ha="left", va="top", fontsize=6.5, color="#444444")
        continue
    ax.text((a + b) / 2, ymax * 0.97, RLAB[name], ha="center", va="top", fontsize=6.5, color="#444444")
ax.bar(edges[:-1] + BIN / 2, hist, width=BIN * 0.92, color="#333333", zorder=3,
       label="detected breakpoints (%d, from %d events)" % (nb, len(events)))
ax.step(edges, np.r_[exp_len, exp_len[-1]], where="post", color="#0072B2", lw=1.1, zorder=4,
        label="expected, length null")
ax.step(edges, np.r_[exp_inf, exp_inf[-1]], where="post", color="#D55E00", lw=1.1, ls="--", zorder=4,
        label="expected, informative-site null")
ax.set_xlim(0, L); ax.set_ylim(0, ymax)
ax.set_xlabel("alignment column (2,778; genome origin at both ends)")
ax.set_ylabel("breakpoints per 50 columns")
sirfold = float(row.sir_fold); infold = float(row.sir_fold_vs_informative)
ax.text(0.995, 0.86, "SIR: %d of %d breakpoints\n%.2f× length null  (95%% CI %.2f–%.2f)\n"
        "%.2f× informative-site null  (%.2f–%.2f)" % (
            in_sir, nb, sirfold, row.sir_fold_cluster_boot_lo, row.sir_fold_cluster_boot_hi,
            infold, row.boot_lo_vs_informative, row.boot_hi_vs_informative),
        transform=ax.transAxes, ha="right", va="top", fontsize=6.3,
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.5))
ax.legend(loc="upper left", bbox_to_anchor=(0.56, 0.62), fontsize=6.3, borderaxespad=0.1, labelspacing=0.3)
ax.tick_params(length=2.5)
ax.text(-0.075, 1.04, "a", transform=ax.transAxes, fontsize=10, fontweight="bold")

bx = fig.add_subplot(gs[1])
sw = pd.read_csv(os.path.join(T, "sir_enrichment_boundary_sweep.csv"))
BC = {"signature_exact": "#222222", "strain_pair_bp": "#009E73"}
BL = {"signature_exact": "exact signature", "strain_pair_bp": "50-nt breakpoint class"}
assert (sw.sir_nt == 173 - 2 * sw.delta_nt).all()   # delta_nt > 0 narrows the SIR
for k, off in [("signature_exact", -1.0), ("strain_pair_bp", 1.0)]:
    d = sw[sw.unit == k].sort_values("sir_nt")
    x = d.sir_nt.values + off
    bx.errorbar(x, d.sir_fold, yerr=[d.sir_fold - d.boot_lo, d.boot_hi - d.sir_fold], fmt="o-",
                color=BC[k], ms=3.5, lw=0.8, elinewidth=0.7, capsize=1.5, label=BL[k])
bx.axhline(1, color="#777777", lw=0.6)
bx.set_xticks([123, 153, 173, 193, 223])
bx.set_xticklabels(["123", "153", "173\n(annotated)", "193", "223"])
bx.set_xlabel("width of the SIR used for the count, nt (boundaries moved by 10 and 25 nt on each side)")
bx.set_ylabel("SIR fold vs length null")
bx.set_ylim(0.5, 5.2)
bx.legend(loc="lower right", fontsize=6.3, ncol=2, bbox_to_anchor=(1.0, 0.02))
bx.tick_params(length=2.5)
bx.text(-0.075, 1.06, "b", transform=bx.transAxes, fontsize=10, fontweight="bold")
fig.subplots_adjust(left=0.085, right=0.985, top=0.95, bottom=0.11)
out = os.path.join(root, "results", "figures", "fig5_breakpoints_%s" % crit)
fig.savefig(out + ".png", dpi=400, facecolor="white"); fig.savefig(out + ".pdf", facecolor="white")
print("checks passed:", checks)
print("versions: numpy", np.__version__, "pandas", pd.__version__, "matplotlib", matplotlib.__version__)
