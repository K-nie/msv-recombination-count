#!/usr/bin/env python3
"""How stable is the module clustering to input order.

Greedy complete linkage depends on the order genomes are presented in. This
re-clusters both halves under repeated random orders and reports the spread in
group counts and in the number of observed capsid-replication combinations.
"""
import sys, collections, random
import numpy as np
sys.path.insert(0, "scripts")
from extract_genes import read_fasta

ALN = "data/processed/msv_935.aln.fasta"
PARTS = {"cap": (173, 1229), "rep": (1403, 2584)}
THRESH = 0.94
REPS = 25

def encode(seqs):
    arr = np.frombuffer("".join(seqs).upper().encode(), dtype=np.uint8)
    return arr.reshape(len(seqs), -1)

def identity_matrix(M):
    ok = ~((M == ord("-")) | (M == ord("N")))
    n = M.shape[0]
    I = np.zeros((n, n))
    for i in range(n):
        shared = ok[i] & ok
        denom = shared.sum(1)
        I[i] = np.where(denom > 0, ((M[i] == M) & shared).sum(1) / np.maximum(denom, 1), 0.0)
    return I

def cluster(I, order, thresh):
    groups = []
    for i in order:
        for g in groups:
            if all(I[i, j] >= thresh for j in g):
                g.append(i); break
        else:
            groups.append([i])
    g_of = {}
    for gi, g in enumerate(sorted(groups, key=len, reverse=True), start=1):
        for i in g:
            g_of[i] = gi
    return g_of, len(groups)

recs = read_fasta(ALN)
n = len(recs)
I = {p: identity_matrix(encode([s[a-1:b] for _, s in recs])) for p, (a, b) in PARTS.items()}
print("identity matrices computed")

rng = random.Random(1)
counts = {"cap": [], "rep": []}; combos = []
for rep in range(REPS):
    order = list(range(n))
    if rep:
        rng.shuffle(order)
    g = {}
    for p in PARTS:
        g[p], k = cluster(I[p], order, THRESH)
        counts[p].append(k)
    combos.append(len({(g["cap"][i], g["rep"][i]) for i in range(n)}))

for p in PARTS:
    c = counts[p]
    print(f"{p}: groups across {REPS} orders, min {min(c)} median {sorted(c)[len(c)//2]} max {max(c)}")
print(f"observed combinations: min {min(combos)} median {sorted(combos)[len(combos)//2]} max {max(combos)}")
print(f"first run (input order) gave cap {counts['cap'][0]}, rep {counts['rep'][0]}, combinations {combos[0]}")
