"""Analysis 27: EU628638 and the MSV-H label.

Reproduces every number in `notes/27_eu628638_strain_h.md`.

Run from the project root:

    python3 scripts/76_eu628638_strain_h.py

Inputs
  data/processed/msv_935.aln.fasta      the 933 aligned genomes
  results/tables/table_s1_accessions.csv  strain, host, country, year
  results/tables/strain_clusters.csv    94% complete-linkage clusters
  results/msv_alrt.treefile             IQ-TREE GTR+G, SH-aLRT on fixed topology
  data/raw/ncbi/msv_complete.gb         the 1,035 downloaded records

Outputs (opened in exclusive-create mode, so a rerun stops instead of
overwriting)
  results/tables/eu628638_identity_profile.csv
  results/tables/excluded_records_origin_motif.csv

Identity follows Muhire et al. 2013 (doi:10.1007/s00705-012-1601-7) as
implemented in `scripts/msv_assign.py`: global Needleman-Wunsch (parasail,
match +2, mismatch -1, gap open 10, gap extend 1), identity = matches over
columns in which neither sequence carries a gap. Tree reading and bipartition
support use DendroPy. Written for parasail 1.3.4 and DendroPy 5.1.3.

The cluster x cluster control takes a few minutes (630 x 42 alignments); every
other step is seconds.
"""
import csv
import os
import re
import statistics
import sys
from collections import Counter

import dendropy
import parasail

ALN = "data/processed/msv_935.aln.fasta"
TAB = "results/tables/table_s1_accessions.csv"
CLU = "results/tables/strain_clusters.csv"
TREE = "results/msv_alrt.treefile"
GB = "data/raw/ncbi/msv_complete.gb"
OUT_ID = "results/tables/eu628638_identity_profile.csv"
OUT_EX = "results/tables/excluded_records_origin_motif.csv"

TARGET = "EU628638"
MOTIF = "TAATATTAC"
# the transferred block 3SEQ assigns to EU628638, as alignment columns
SEG = range(1243, 1444)  # 0-based; columns 1244-1443 one-based

MAT = parasail.matrix_create("ACGTN", 2, -1)


def accession(header):
    """Accession from an alignment header; RefSeq accessions hold an underscore."""
    parts = header.split("_")
    return "_".join(parts[:2]) if parts[0] == "NC" else parts[0]


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def pid(a, b):
    res = parasail.nw_trace_scan_16(a, b, 10, 1, MAT)
    q, t = res.traceback.query, res.traceback.ref
    m = n = 0
    for x, y in zip(q, t):
        if x == "-" or y == "-":
            continue
        n += 1
        if x == y:
            m += 1
    return m / n if n else float("nan")


def column_identity(a, b, cols):
    m = n = 0
    for i in cols:
        x, y = a[i], b[i]
        if x == "-" or y == "-":
            continue
        n += 1
        if x == y:
            m += 1
    return m / n if n else float("nan")


def genbank_sequences(path):
    recs, acc, seq, in_origin = {}, None, [], False
    with open(path) as fh:
        for line in fh:
            if line.startswith("ACCESSION"):
                acc, seq, in_origin = line.split()[1], [], False
            elif line.startswith("ORIGIN"):
                in_origin = True
            elif line.startswith("//"):
                if acc:
                    recs[acc] = "".join(seq).upper()
                acc, in_origin = None, False
            elif in_origin:
                seq.append(re.sub(r"[^a-zA-Z]", "", line))
    return recs


def main():
    aligned = {accession(h): s.upper() for h, s in read_fasta(ALN).items()}
    ungapped = {k: v.replace("-", "") for k, v in aligned.items()}
    meta = {r["accession"]: r for r in csv.DictReader(open(TAB))}
    cluster = {r["accession"]: r["cluster"] for r in csv.DictReader(open(CLU))}
    strain = {a: meta.get(a, {}).get("strain", "") for a in aligned}
    print(f"{len(aligned)} aligned genomes, {len(aligned[TARGET])} columns")

    # ---------------------------------------------------------------- identity
    target_un, target_al = ungapped[TARGET], aligned[TARGET]
    n_cols = len(target_al)
    seg = set(SEG)
    rest = [i for i in range(n_cols) if i not in seg]

    rows = []
    for acc, seq in ungapped.items():
        if acc == TARGET:
            continue
        r = meta.get(acc, {})
        rows.append(
            dict(
                accession=acc,
                strain=r.get("strain", ""),
                host=r.get("host", ""),
                country=r.get("country", ""),
                year=r.get("collection_year", ""),
                identity_whole_genome_nw=round(pid(target_un, seq), 6),
                identity_backbone_cols=round(
                    column_identity(target_al, aligned[acc], rest), 6
                ),
                identity_segment_1244_1443=round(
                    column_identity(target_al, aligned[acc], seg), 6
                ),
            )
        )
    rows.sort(key=lambda r: -r["identity_whole_genome_nw"])
    with open(OUT_ID, "x", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT_ID}")

    print(f"\ncontrol: {TARGET} against itself {pid(target_un, target_un):.4f} (expect 1)")
    print(f"\nnearest genomes to {TARGET}:")
    for r in rows[:5]:
        print(f"  {r['identity_whole_genome_nw']:.4f}  {r['accession']}  strain {r['strain']}")

    print("\nmaximum identity by strain, whole genome / backbone / transferred block:")
    by_strain = {}
    for r in rows:
        by_strain.setdefault(r["strain"] or "unassigned", []).append(r)
    for st in sorted(by_strain, key=lambda s: -max(
            r["identity_whole_genome_nw"] for r in by_strain[s])):
        grp = by_strain[st]
        whole = max(grp, key=lambda r: r["identity_whole_genome_nw"])
        back = max(grp, key=lambda r: r["identity_backbone_cols"])
        block = max(grp, key=lambda r: r["identity_segment_1244_1443"])
        print(
            f"  {st:11s} n={len(grp):3d}  "
            f"{whole['identity_whole_genome_nw']:.4f} ({whole['accession']})  "
            f"{back['identity_backbone_cols']:.4f}  "
            f"{block['identity_segment_1244_1443']:.4f} ({block['accession']})"
        )

    # ------------------------------------------------------------------- tree
    tree = dendropy.Tree.get(path=TREE, schema="newick", preserve_underscores=True)
    tree.encode_bipartitions()
    tips = {accession(l.taxon.label): l for l in tree.leaf_node_iter()}
    tip = tips[TARGET]
    lengths = [l.edge_length for l in tree.leaf_node_iter()]
    print(
        f"\nterminal branch of {TARGET}: {tip.edge_length:.4f}; "
        f"median {statistics.median(lengths):.4f}; "
        f"rank {sorted(lengths, reverse=True).index(tip.edge_length) + 1} of {len(lengths)}"
    )
    print("placement, unrooted as IQ-TREE wrote the tree:")
    node = tip
    for _ in range(3):
        parent = node.parent_node
        if parent is None:
            break
        print(f"  node support {parent.label}, {len(parent.leaf_nodes())} tips:")
        for child in parent.child_nodes():
            labs = [accession(x.taxon.label) for x in child.leaf_nodes()]
            print(
                f"    {len(labs):3d} tips  support {child.label}  "
                f"{dict(Counter(strain.get(a) or 'unassigned' for a in labs))}"
            )
        node = parent

    # Monophyly is tested as a bipartition of the unrooted tree, as scripts/56
    # does, because the tree IQ-TREE writes carries no meaningful root and an
    # MRCA test on an arbitrary root can call a true clade non-monophyletic.
    print("\nmonophyly of every strain label, as an unrooted split:")
    groups = {}
    for acc, st in strain.items():
        groups.setdefault(st or "unassigned", []).append(acc)
    edges = {}
    for node in tree.preorder_node_iter():
        if node.parent_node is None:
            continue
        leaves = frozenset(accession(x.taxon.label) for x in node.leaf_nodes())
        edges[leaves] = node.label
    everything = frozenset(tips)
    for st in sorted(groups):
        members = frozenset(a for a in groups[st] if a in tips)
        if len(members) < 2:
            print(f"  {st:11s} n={len(members)} single genome, monophyly undefined")
            continue
        label = edges.get(members, edges.get(everything - members))
        if label is None:
            # not a split: report the smallest edge that contains the group
            containing = min(
                (ls for ls in edges if members <= ls), key=len, default=everything
            )
            other = containing - members
            print(
                f"  {st:11s} n={len(members):3d}  not a split; smallest containing "
                f"group {len(containing):3d} tips, support {edges.get(containing)}, "
                f"also holding {dict(Counter(strain.get(a) or 'unassigned' for a in other))}"
            )
        else:
            print(f"  {st:11s} n={len(members):3d}  monophyletic, SH-aLRT {label}")

    # ------------------------------------------- origin motif in the 1,035 records
    recs = genbank_sequences(GB)
    in_aln = set(aligned)
    linear = sum(1 for s in recs.values() if MOTIF in s)
    circular = sum(1 for s in recs.values() if MOTIF in s + s[: len(MOTIF) - 1])
    multi = sum(1 for s in recs.values() if (s + s[: len(MOTIF) - 1]).count(MOTIF) > 1)
    print(
        f"\n{len(recs)} records: motif in the deposited sequence {linear}, "
        f"treated as circular {circular}, more than one copy {multi}"
    )
    ex = []
    for acc, s in recs.items():
        if acc in in_aln:
            continue
        lin = s.count(MOTIF)
        circ = (s + s[: len(MOTIF) - 1]).count(MOTIF)
        m = {k: v for k, v in (meta.get(acc) or {}).items()}
        ex.append(
            dict(
                accession=acc,
                length=len(s),
                motif_in_linear_sequence=lin,
                motif_when_treated_as_circular=circ,
                motif_spans_record_junction=int(lin == 0 and circ > 0),
            )
        )
    ex.sort(key=lambda r: r["accession"])
    with open(OUT_EX, "x", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(ex[0].keys()))
        w.writeheader()
        w.writerows(ex)
    print(
        f"wrote {OUT_EX}: {len(ex)} excluded records, "
        f"{sum(r['motif_spans_record_junction'] for r in ex)} span the junction"
    )

    # --------------------------------------------------------------- controls
    if "--controls" in sys.argv:
        def group(c):
            return [k for k in ungapped if cluster.get(k) == c]

        def maximum(xs, ys):
            best = (0.0, None, None)
            for x in xs:
                for y in ys:
                    v = pid(ungapped[x], ungapped[y])
                    if v > best[0]:
                        best = (v, x, y)

            return best

        def by_label(st):
            return [k for k in ungapped if strain.get(k) == st]

        print("\ncontrols against notes/00_strain_assignment.md")
        v, x, y = maximum(by_label("C"), by_label("K"))
        print(f"  MSV-C vs MSV-K   {v:.4f} ({x}, {y})   recorded 0.9341")
        v, x, y = maximum(group("12"), group("16"))
        print(f"  cluster 12 vs 16 {v:.4f} ({x}, {y})   recorded 0.9134 as 'MSV-A vs MSV-B'")


if __name__ == "__main__":
    for path in (ALN, TAB, CLU, TREE, GB):
        if not os.path.exists(path):
            sys.exit(f"missing input: {path} (run from the project root)")
    main()
