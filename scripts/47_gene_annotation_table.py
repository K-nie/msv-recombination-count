#!/usr/bin/env python3
"""
Gene / region coordinates for the figures, in ALIGNMENT COLUMNS, derived from the GenBank
annotation of the genomes themselves (not typed): every genome in the 933-genome alignment
that has CDS features in data/raw/ncbi/msv_complete.gb is mapped through its own alignment row,
and the modal start/end of each protein across genomes is reported with its spread.

    python3 scripts/47_gene_annotation_table.py [project_root]

Method: a record's sequence is located in its alignment row (the alignment sequences are origin-
normalised, so the record may be a rotation; the rotation offset is found by exact search of the
row's first 40 nt in the doubled record). Each CDS part (1-based genome coordinates, strand-aware)
is converted to ungapped rotated coordinates, then to alignment columns.
Classes are named by product text: MP (movement protein / MP), CP (capsid / coat protein),
RepA, Rep (replication-associated protein; two exons). SIR = the gap between the CP stop and the
Rep exon-2 start, LIR = everything outside the coding region (wraps the origin).
Writes results/tables/msv_gene_annotation.csv (feature, type, start, end, strand, n_genomes,
start_range, end_range) and results/tables/msv_gene_annotation_by_genome.csv.
"""
import collections, os, re, sys
import numpy as np, pandas as pd
from Bio import SeqIO

root = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.abspath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
aln = {}
cur = None
for l in open(os.path.join(root, "data/processed/msv_935.aln.fasta")):
    l = l.rstrip()
    if l.startswith(">"): cur = l[1:]; aln[cur] = []
    else: aln[cur].append(l)
aln = {k: "".join(v).upper() for k, v in aln.items()}
L = len(next(iter(aln.values())))
acc = {re.split(r"_(?:MSV[A-K]|unassigned)_", k)[0]: k for k in aln}
assert len(acc) == 933 and L == 2778

def cls(product):
    p = product.lower()
    if p in ("repa",) or "repa " in p + " " or "repa protein" in p: return "RepA"
    if "repb" in p: return None
    if "movement" in p or p.startswith("mp") or "10.9" in p: return "MP"
    if "capsid" in p or "coat" in p or p == "cp": return "CP"
    if "replication" in p or p == "rep": return "Rep"
    return None

rows = []
n_rot_fail = 0
for r in SeqIO.parse(os.path.join(root, "data/raw/ncbi/msv_complete.gb"), "genbank"):
    a = r.id.split(".")[0]
    if a not in acc: continue
    row = aln[acc[a]]
    ung = row.replace("-", "")
    seq = str(r.seq).upper(); N = len(seq)
    key = ung[:40]
    dbl = seq + seq
    fwd = True
    pos = dbl.find(key)
    if pos < 0 or pos >= N:
        from Bio.Seq import Seq
        rc = str(Seq(seq).reverse_complement()); dbl = rc + rc; pos = dbl.find(key); fwd = False
        if pos < 0 or pos >= N: n_rot_fail += 1; continue
    # column of each ungapped index
    cols = np.flatnonzero(np.frombuffer(row.encode(), dtype="S1") != b"-") + 1   # 1-based column of k-th base
    def gpos_to_col(g):                      # g: 0-based genome coordinate on the record's strand
        gg = g if fwd else (N - 1 - g)
        k = (gg - pos) % N
        return int(cols[k]) if k < len(cols) else None
    for f in r.features:
        if f.type != "CDS": continue
        c = cls(f.qualifiers.get("product", [""])[0])
        if c is None: continue
        strand = "+" if f.location.strand == 1 else "-"
        parts = sorted([(int(p.start), int(p.end) - 1) for p in f.location.parts])
        cs = [(gpos_to_col(s), gpos_to_col(e)) for s, e in parts]
        if any(x is None or y is None for x, y in cs): continue
        cs = [(min(x, y), max(x, y)) for x, y in cs]
        rows.append(dict(accession=a, cls=c, strand=strand, n_parts=len(cs),
                         start=min(x for x, _ in cs), end=max(y for _, y in cs),
                         exon1=cs[0] if len(cs) > 1 else None, exon2=cs[-1] if len(cs) > 1 else None))
df = pd.DataFrame(rows)
df.to_csv(os.path.join(root, "results/tables/msv_gene_annotation_by_genome.csv"), index=False)
print("genomes mapped:", df.accession.nunique(), " rotation failures:", n_rot_fail)
print(df.groupby(["cls", "strand", "n_parts"]).size())
mode = lambda s: collections.Counter(s).most_common(1)[0]
out = []
for c, g in df.groupby("cls"):
    ms, ns = mode(g.start); me, ne = mode(g.end)
    out.append(dict(feature=c, type="gene", start=ms, end=me, strand=g.strand.mode()[0], n_genomes=len(g),
                    n_at_modal_start=ns, n_at_modal_end=ne,
                    start_range="%d-%d" % (g.start.min(), g.start.max()), end_range="%d-%d" % (g.end.min(), g.end.max())))
ann = pd.DataFrame(out)
print(ann.to_string())
ann.to_csv(os.path.join(root, "results/tables/msv_gene_annotation_raw.csv"), index=False)

# ---- final table for the figures: genes at modal coordinates, regions derived from them
g = {r.feature: r for r in ann.itertuples()}
rep = df[df.cls == "Rep"]
rep_e1 = collections.Counter(rep.exon1).most_common(1)[0][0]; rep_e2 = collections.Counter(rep.exon2).most_common(1)[0][0]
sir = (int(g["CP"].end) + 1, int(g["Rep"].start) - 1)               # CP stop .. Rep start (Rep/RepA are on the other strand)
lir_hi = (int(g["Rep"].end) + 1, L)                                  # after the Rep/RepA stop, to the end of the alignment
lir_lo = (1, int(g["MP"].start) - 1)                                 # origin-normalised: LIR continues past the origin up to MP
rows = []
for f in ["MP", "CP", "Rep", "RepA"]:
    r = g[f]; rows.append(dict(feature=f, type="gene", start=int(r.start), end=int(r.end), strand=r.strand, n_genomes=int(r.n_genomes)))
rows += [dict(feature="SIR", type="region", start=sir[0], end=sir[1], strand="+", n_genomes=len(df.accession.unique())),
         dict(feature="LIR", type="region", start=lir_hi[0], end=lir_hi[1], strand="+", n_genomes=len(df.accession.unique())),
         dict(feature="LIR", type="region", start=lir_lo[0], end=lir_lo[1], strand="+", n_genomes=len(df.accession.unique()))]
fin = pd.DataFrame(rows); fin["note"] = ""
fin.loc[fin.feature == "Rep", "note"] = "two exons, modal exon1 %s exon2 %s" % (rep_e1, rep_e2)
fin.to_csv(os.path.join(root, "results/tables/msv_gene_annotation.csv"), index=False)
print(fin.to_string())
