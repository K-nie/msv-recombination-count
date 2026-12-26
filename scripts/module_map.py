#!/usr/bin/env python3
"""Assign each genome's two modules to a lineage and map which combinations exist.

Mastrevirus genomes carry a virion-sense unit (MP, CP) and a complementary-sense
unit (Rep, RepA), separated by the two intergenic regions. Recombination
breakpoints in this dataset concentrate in the small intergenic region, which is
the boundary between them, so each genome is treated as a pair of modules.

Each module is assigned to the lineage whose consensus it most closely matches,
by identity over alignment columns where neither sequence carries a gap. A call
is made only when the best match beats the runner-up by more than MARGIN.

Usage: python3 module_map.py
"""
import sys, csv, collections
sys.path.insert(0, "scripts")
from extract_genes import read_fasta

ALN = "data/processed/msv_935.aln.fasta"
CAP = (173, 1229)    # virion-sense: MP and CP, 1-based inclusive
REP = (1403, 2584)   # complementary-sense: Rep and RepA
MARGIN = 0.01        # minimum lead over the runner-up for a call

def strain_of(name):
    p = name.split("_")
    s = p[1] if len(p) > 1 else "?"
    return "SIS" if s == "unassigned" else s.replace("MSV", "")

def ident(a, b):
    m = n = 0
    for x, y in zip(a, b):
        if x == "-" or y == "-":
            continue
        n += 1
        if x == y:
            m += 1
    return m / n if n else 0.0

def consensus(seqs):
    out = []
    for i in range(len(seqs[0])):
        col = collections.Counter(s[i] for s in seqs if s[i] != "-")
        out.append(col.most_common(1)[0][0] if col else "-")
    return "".join(out)

recs = read_fasta(ALN)
half = {name: {"cap": seq[CAP[0]-1:CAP[1]], "rep": seq[REP[0]-1:REP[1]]}
        for name, seq in recs}
lab = {name: strain_of(name) for name, _ in recs}
print("genomes:", len(recs))
print("labels:", dict(collections.Counter(lab.values())))

# consensus per lineage per module, from the labelled genomes
cons = {}
for part in ("cap", "rep"):
    for L in set(lab.values()):
        seqs = [half[n][part] for n in half if lab[n] == L]
        if len(seqs) >= 2:
            cons[(part, L)] = consensus(seqs)
lineages = sorted({L for part, L in cons})
print("lineages with a consensus:", lineages)

rows = []
for name in half:
    call = {}
    for part in ("cap", "rep"):
        sc = sorted(((ident(half[name][part], cons[(part, L)]), L)
                     for L in lineages if (part, L) in cons), reverse=True)
        best, runner = sc[0], sc[1]
        call[part] = (best[1], best[0], runner[1], runner[0],
                      best[0] - runner[0] >= MARGIN)
    rows.append(dict(genome=name, label=lab[name],
                     cap_lineage=call["cap"][0], cap_id=round(call["cap"][1], 4),
                     cap_runner=call["cap"][2], cap_margin=round(call["cap"][1]-call["cap"][3], 4),
                     cap_called=call["cap"][4],
                     rep_lineage=call["rep"][0], rep_id=round(call["rep"][1], 4),
                     rep_runner=call["rep"][2], rep_margin=round(call["rep"][1]-call["rep"][3], 4),
                     rep_called=call["rep"][4]))

with open("results/tables/module_assignments.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

called = [r for r in rows if r["cap_called"] and r["rep_called"]]
print(f"\nboth modules called confidently: {len(called)} of {len(rows)}")

pairs = collections.Counter((r["cap_lineage"], r["rep_lineage"]) for r in called)
print(f"distinct module combinations observed: {len(pairs)}")
print("\ncombination  n   (* = mismatched modules)")
for (c, r), n in pairs.most_common():
    print(f"  {c:>4} / {r:<4} {n:>4}  {'*' if c != r else ''}")

mixed = sum(n for (c, r), n in pairs.items() if c != r)
print(f"\ngenomes whose two modules come from different lineages: {mixed}")

caps = sorted({c for c, _ in pairs}); reps = sorted({r for _, r in pairs})
print(f"capsid-side lineages in use: {caps}")
print(f"replication-side lineages in use: {reps}")
print(f"\npossible combinations of those: {len(caps)*len(reps)}")
print(f"observed: {len(pairs)}")
print(f"one event away but not observed: {len(caps)*len(reps) - len(pairs)}")

with open("results/tables/module_pairs.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["cap_lineage","rep_lineage","n","observed","mismatched"])
    for c in caps:
        for r in reps:
            n = pairs.get((c, r), 0)
            w.writerow([c, r, n, int(n > 0), int(c != r)])
print("\nwrote results/tables/module_assignments.csv and module_pairs.csv")
