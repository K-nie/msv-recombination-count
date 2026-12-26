#!/usr/bin/env python3
"""Cluster each genome half independently, then cross-tabulate the two.

Strain labels are assigned on whole-genome identity, so a genome of strain X
matches X on both halves by construction and ancestral recombination is
invisible. This script instead clusters the virion-sense half and the
complementary-sense half separately, using the same criterion as the strain
assignment (complete linkage at 94% pairwise identity, Muhire et al. 2013,
identity counted over columns where neither sequence carries a gap).

Crossing the two clusterings shows which capsid-side groups occur with which
replication-side groups, which is what the reachability argument needs.

Usage: python3 module_cluster.py
"""
import sys, re, csv, collections
import numpy as np
sys.path.insert(0, "scripts")
from extract_genes import read_fasta

ALN = "data/processed/msv_935.aln.fasta"
PARTS = {"cap": (173, 1229), "rep": (1403, 2584)}
THRESH = 0.94

def encode(seqs):
    arr = np.frombuffer("".join(seqs).upper().encode(), dtype=np.uint8)
    return arr.reshape(len(seqs), -1)

def identity_matrix(M):
    gap = (M == ord("-")) | (M == ord("N"))
    ok = ~gap
    n = M.shape[0]
    I = np.zeros((n, n))
    for i in range(n):
        shared = ok[i] & ok
        same = (M[i] == M) & shared
        denom = shared.sum(1)
        I[i] = np.where(denom > 0, same.sum(1) / np.maximum(denom, 1), 0.0)
    return I

def complete_linkage(I, thresh):
    """Groups in which every pair is at or above thresh identity."""
    n = I.shape[0]
    order = list(range(n))
    groups = []
    for i in order:
        placed = False
        for g in groups:
            if all(I[i, j] >= thresh for j in g):
                g.append(i); placed = True; break
        if not placed:
            groups.append([i])
    return groups

recs = read_fasta(ALN)
names = [n for n, _ in recs]
def label(nm):
    """Strain from the name's strain token: MSVA ... MSVK, or unassigned.

    Read with a regex rather than by splitting on "_" and taking field 1:
    that breaks on RefSeq accessions, where the first field is NC. It gave
    NC_075135_MSVA_c13_NA the label "075135" although the genome is MSV-A.
    The unassigned genomes keep the SIS code this script has always written.
    """
    m = re.search(r"_(MSV[A-Z]|unassigned)_", nm)
    if not m:
        return "?"
    s = m.group(1)
    return "SIS" if s == "unassigned" else s.replace("MSV", "")
lab = [label(n) for n in names]

assign = {}
for part, (a, b) in PARTS.items():
    M = encode([s[a-1:b] for _, s in recs])
    I = identity_matrix(M)
    groups = complete_linkage(I, THRESH)
    groups.sort(key=len, reverse=True)
    g_of = {}
    for gi, g in enumerate(groups, start=1):
        for i in g:
            g_of[i] = gi
    assign[part] = g_of
    sizes = [len(g) for g in groups]
    print(f"{part}: {len(groups)} groups at {THRESH:.0%} identity, sizes {sizes[:12]}")
    comp = collections.defaultdict(collections.Counter)
    for i, nm in enumerate(names):
        comp[g_of[i]][lab[i]] += 1
    for gi in sorted(comp)[:12]:
        print(f"   group {gi:>2} (n={sum(comp[gi].values()):>3}): {dict(comp[gi])}")

pairs = collections.Counter((assign["cap"][i], assign["rep"][i]) for i in range(len(names)))
caps = sorted({c for c, _ in pairs}); reps = sorted({r for _, r in pairs})
print(f"\ncapsid-side groups: {len(caps)}   replication-side groups: {len(reps)}")
print(f"possible combinations: {len(caps)*len(reps)}")
print(f"observed combinations: {len(pairs)}")
print("\ncombination  n")
for (c, r), n in pairs.most_common():
    print(f"  cap{c:>2} / rep{r:<2} {n:>4}")

with open("results/tables/module_clusters.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["genome","strain_label","cap_group","rep_group"])
    for i, nm in enumerate(names):
        w.writerow([nm, lab[i], assign["cap"][i], assign["rep"][i]])
with open("results/tables/module_cross.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["cap_group","rep_group","n","observed"])
    for c in caps:
        for r in reps:
            n = pairs.get((c, r), 0)
            w.writerow([c, r, n, int(n > 0)])
print("\nwrote results/tables/module_clusters.csv and module_cross.csv")
