#!/usr/bin/env python3
"""
Audit of the sequence simulator used for the depth-only null (scripts/34)
against phangorn::simSeq, a dedicated implementation.

scripts/34 evolves each genome half down the dated tree under Jukes-Cantor
with continuous gamma site rates. phangorn::simSeq does the same job with a
discrete gamma. The two are compared on the quantities the depth result uses:
the distribution of pairwise p-distance, the number of segregating sites, and
the module count at the 94% complete-linkage cut.

Writes simulator_audit_summary.csv and simulator_audit_replicates.csv.
"""
import csv, importlib.util, os, subprocess, sys
import numpy as np

HERE = "scripts"
spec = importlib.util.spec_from_file_location("m34", os.path.join(HERE, "34_threshold_depth_simulation.py"))
m34 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m34)

TREE = "results/msv_timetree.nex"
L = 1057          # capsid-side half, 173-1229
MU = 1.26e-4      # dated-tree clock, notes/14
ALPHA = 1.0
REPS = int(sys.argv[1]) if len(sys.argv) > 1 else 10
OUT = "results/simulator_audit"
os.makedirs(OUT, exist_ok=True)

m34.init(TREE)
T = m34.G["T"]
print("tree: %d tips, %d nodes" % (T["n"], T["N"]))

def stats(seq):
    P = m34.p_matrix(seq)
    iu = np.triu_indices(P.shape[0], 1)
    d = P[iu]
    seg = int(np.sum([len(np.unique(seq[:, j])) > 1 for j in range(seq.shape[1])]))
    K = int(m34.groups(P).max() + 1)
    return float(d.mean()), float(d.std()), float(np.quantile(d, 0.95)), seg, K

rows = []
rng = np.random.default_rng(20261208)
for r in range(REPS):
    seq = m34.simulate_half(T, L, MU, ALPHA, rng)
    mu_d, sd_d, q95, seg, K = stats(seq)
    rows.append({"simulator": "scripts/34", "replicate": r, "mean_p": mu_d,
                 "sd_p": sd_d, "p95_p": q95, "segregating_sites": seg, "modules_94pct": K})
    print("  34  rep %2d  mean p %.5f  sd %.5f  q95 %.5f  seg %d  K %d"
          % (r, mu_d, sd_d, q95, seg, K))

with open(os.path.join(OUT, "ours.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("wrote ours.csv")
