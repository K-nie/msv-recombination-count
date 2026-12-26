#!/usr/bin/env python3
"""
116: the re-rotation control for the breakpoint hotspots.

Both reported hotspots sit near the origin that the genomes were rotated to:
the short intergenic region is the junction's neighbour, and the second
hotspot covers the origin itself. An alignment is least reliable where its
sequences were cut and rejoined, so a hotspot there is exactly what a rotation
artefact would look like. This control rules that out by repeating the whole
screen on genomes rotated to a second origin in mid-Rep, as far from both
hotspots as a circular genome allows, and asking whether the same windows
still come out enriched.

What it does

  1. Builds a column map from the re-rotated alignment to the canonical one.
     The map is taken per sequence and then by majority, not assumed from the
     offset: MAFFT is free to place gaps differently on a re-rotated input, so
     the two alignments need not be a clean circular shift of one another.
  2. Concatenates the re-rotation screen's chunks into one triplets file in
     the same shape as the canonical screen's, with every breakpoint interval
     carried back into canonical columns.
  3. Leaves the enrichment itself to script 50b, which is the code the
     published numbers came from. Re-implementing it here would test this
     script rather than the rotation.

Usage

    python3 scripts/116_rerotation_control.py \
        --canonical data/processed/msv_935.aln.fasta \
        --rotated   <dir>/msv933_rot2000.aln.fasta \
        --chunks    <dir>/chunks \
        --out       results/rerotation/

Then run the enrichment on the mapped triplets exactly as for the canonical
screen:

    python3 scripts/50b_sir_enrichment_genbank_coords.py \
        --triplets results/rerotation/msv933_rerot_triplets_mapped.csv

Inputs
  data/processed/msv_935.aln.fasta   the canonical 933-genome alignment
  the re-rotated alignment and the 12 chunk directories from the cluster run

Outputs
  results/rerotation/column_map.csv                  B column -> A column, with support
  results/rerotation/msv933_rerot_triplets_mapped.csv  canonical-coordinate triplets
  results/rerotation/mapping_diagnostics.txt         how well the map behaved

Written for the MSV durability analysis. Python 3.11, no third-party imports.
"""

import argparse
import csv
import os
import sys
from collections import Counter


def read_fasta(path):
    """Ordered (name, sequence) pairs. The alignment is small enough to hold."""
    names, seqs, cur = [], [], []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur))
                names.append(line[1:])
                cur = []
            else:
                cur.append(line)
    if cur:
        seqs.append("".join(cur))
    if len(names) != len(seqs):
        raise SystemExit(f"{path}: {len(names)} headers but {len(seqs)} sequences")
    return list(zip(names, seqs))


GAPS = set("-?.~")


def col_to_index(row):
    """
    Per alignment column, the 0-based index of that base in the ungapped
    sequence, or None at a gap. Also returns the inverse.
    """
    fwd = [None] * len(row)
    inv = []
    j = 0
    for c, ch in enumerate(row):
        if ch not in GAPS:
            fwd[c] = j
            inv.append(c)
            j += 1
    return fwd, inv


def build_column_map(canonical, rotated, offset_col):
    """
    For every column of the rotated alignment, the canonical column that most
    sequences agree it corresponds to.

    The rotation was applied to each ungapped genome, by a number of bases
    counted from that genome's own row, so the correspondence is exact per
    sequence; the majority is only needed because columns differ in which
    sequences carry a base there.
    """
    can = dict(canonical)
    missing = [n for n, _ in rotated if n not in can]
    if missing:
        raise SystemExit(f"{len(missing)} rotated records are not in the canonical alignment")

    width = len(rotated[0][1])
    votes = [Counter() for _ in range(width)]

    for name, brow in rotated:
        arow = can[name]
        a_fwd, a_inv = col_to_index(arow)
        b_fwd, _ = col_to_index(brow)
        length = len(a_inv)
        if length == 0:
            continue
        # bases of this genome lying before the rotation column, which is how
        # many positions its sequence was turned by
        k = sum(1 for ch in arow[:offset_col] if ch not in GAPS)
        for c in range(width):
            j = b_fwd[c]
            if j is None:
                continue
            votes[c][a_inv[(j + k) % length]] += 1

    rows = []
    for c in range(width):
        if not votes[c]:
            rows.append((c + 1, None, 0, 0.0))
            continue
        best, n = votes[c].most_common(1)[0]
        total = sum(votes[c].values())
        rows.append((c + 1, best + 1, total, n / total))
    return rows


def map_position(cmap, pos):
    """
    A rotated-alignment column carried into canonical coordinates. Columns
    where no sequence has a base fall back to the nearest mapped column, which
    keeps an interval endpoint from vanishing.
    """
    i = pos - 1
    if i < 0 or i >= len(cmap):
        raise ValueError(f"column {pos} is outside the alignment")
    if cmap[i][1] is not None:
        return cmap[i][1]
    for d in range(1, len(cmap)):
        for j in (i - d, i + d):
            if 0 <= j < len(cmap) and cmap[j][1] is not None:
                return cmap[j][1]
    raise ValueError("the column map is empty")


def collect_chunks(chunk_dir):
    """Every chunk's rows, with one header kept. Chunks split children only."""
    hdr, rows = None, []
    files = sorted(
        os.path.join(dp, f)
        for dp, _, fs in os.walk(chunk_dir)
        for f in fs
        if f.endswith(".rec.csv")
    )
    if not files:
        raise SystemExit(f"no .rec.csv under {chunk_dir}")
    for path in files:
        with open(path) as fh:
            rr = list(csv.reader(fh))
        if not rr:
            continue
        if hdr is None:
            hdr = rr[0]
        elif rr[0] != hdr:
            raise SystemExit(f"{path}: header differs from the first chunk")
        rows.extend(rr[1:])
    return hdr, rows, files


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--canonical", default="data/processed/msv_935.aln.fasta")
    ap.add_argument("--rotated", required=True)
    ap.add_argument("--chunks", required=True)
    ap.add_argument("--out", default="results/rerotation")
    ap.add_argument("--offset-col", type=int, default=2000,
                    help="canonical column that became position 1 after rotation")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    canonical = read_fasta(args.canonical)
    rotated = read_fasta(args.rotated)
    print(f"canonical {len(canonical)} x {len(canonical[0][1])}, "
          f"rotated {len(rotated)} x {len(rotated[0][1])}")

    cmap = build_column_map(canonical, rotated, args.offset_col)
    with open(os.path.join(args.out, "column_map.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["rotated_col", "canonical_col", "sequences_voting", "agreement"])
        w.writerows(cmap)

    mapped = [r for r in cmap if r[1] is not None]
    weak = [r for r in mapped if r[3] < 0.95]
    diag = [
        f"columns in the rotated alignment : {len(cmap)}",
        f"columns that map                 : {len(mapped)}",
        f"columns below 95% agreement      : {len(weak)}",
        f"rotated column 1 maps to         : {cmap[0][1]}",
        f"declared rotation column         : {args.offset_col}",
    ]

    hdr, rows, files = collect_chunks(args.chunks)
    i_bp = hdr.index("breakpoints")
    out_rows = []
    for r in rows:
        r = list(r)
        for i in range(i_bp, len(r)):
            cell = r[i].strip()
            if not cell:
                continue
            parts = []
            for part in cell.split("&"):
                a, b = part.strip().split("-")
                parts.append(f"{map_position(cmap, int(a))}-{map_position(cmap, int(b))}")
            r[i] = " & ".join(parts)
        out_rows.append(r)

    dest = os.path.join(args.out, "msv933_rerot_triplets_mapped.csv")
    with open(dest, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(hdr)
        w.writerows(out_rows)

    diag += [
        f"chunks read                      : {len(files)}",
        f"flagged sequences (rotated screen): {len(out_rows)}",
        f"mapped triplets written to       : {dest}",
    ]
    with open(os.path.join(args.out, "mapping_diagnostics.txt"), "w") as fh:
        fh.write("\n".join(diag) + "\n")
    print("\n".join(diag))


if __name__ == "__main__":
    main()
