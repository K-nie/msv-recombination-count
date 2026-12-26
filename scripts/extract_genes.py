#!/usr/bin/env python3
"""Cut the three usable MSV genes out of the 933-genome whole-genome alignment and
write codon alignments for HyPhy.

Genes are taken as alignment-column intervals, read per genome, gap-stripped
before translation (translating aligned columns codon-wise breaks the frame),
trimmed to a multiple of three, then translated. A genome is kept only if its
protein is at the modal length and carries no internal stop. Terminal stops are
removed because HyPhy rejects them.

Rep is left out: it is spliced from two exons and the splice site moves between
genomes, so a single pair of intervals gives internal stops in a third of them.

Usage: python3 extract_genes.py <alignment.fasta> <outdir>
"""
import sys, os, collections

CODON = {}
B = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
i = 0
for a in B:
    for b in B:
        for c in B:
            CODON[a + b + c] = AAS[i]; i += 1

COMP = str.maketrans("ACGTacgtNn-", "TGCAtgcaNn-")

def revcomp(s):
    return s.translate(COMP)[::-1]

def translate(nt):
    nt = nt.upper()
    return "".join(CODON.get(nt[j:j + 3], "X") for j in range(0, len(nt) - len(nt) % 3, 3))

def read_fasta(path):
    name, buf, out = None, [], []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(buf)))
                name, buf = line[1:], []
            else:
                buf.append(line)
    if name is not None:
        out.append((name, "".join(buf)))
    return out

# alignment columns, 1-based inclusive, strand
GENES = {
    "MP":   ([(173, 484)], "+"),
    "CP":   ([(495, 1229)], "+"),
    "RepA": ([(1761, 2584)], "-"),
}

# first 40 residues of the MSV-A capsid protein (UniProt P06448, as deposited in
# PDB 8UGQ); used only to check that the CP interval is in frame
CP_REF = "MSTSKRKRGDDSNWSKRVTKKKPSSAGLKRAGSKADRPSL"

def gene_nt(seq, parts, strand):
    s = "".join(seq[a - 1:b] for a, b in parts)
    return revcomp(s) if strand == "-" else s

def main(aln_path, outdir):
    os.makedirs(outdir, exist_ok=True)
    recs = read_fasta(aln_path)
    print("genomes in alignment:", len(recs))
    for gene, (parts, strand) in GENES.items():
        prots, nts = {}, {}
        for name, seq in recs:
            raw = gene_nt(seq, parts, strand).replace("-", "")
            raw = raw[:len(raw) - len(raw) % 3]
            aa = translate(raw)
            prots[name] = aa
            nts[name] = raw
        lens = collections.Counter(len(a.rstrip("*")) for a in prots.values())
        modal = lens.most_common(1)[0][0]
        keep = [n for n in prots
                if len(prots[n].rstrip("*")) == modal and "*" not in prots[n].rstrip("*")
                and "X" not in prots[n]]
        print(f"{gene}: modal protein length {modal}, kept {len(keep)}/{len(recs)}; "
              f"length spectrum {lens.most_common(4)}")
        if gene == "CP":
            hits = [n for n in keep if prots[n].startswith(CP_REF[:12])]
            print(f"  CP frame check: {len(hits)}/{len(keep)} genomes start {CP_REF[:12]}")
        with open(os.path.join(outdir, gene + ".fna"), "w") as fo, \
             open(os.path.join(outdir, gene + ".faa"), "w") as fa:
            for n in keep:
                aa = prots[n].rstrip("*")
                fo.write(f">{n}\n{nts[n][:len(aa) * 3]}\n")
                fa.write(f">{n}\n{aa}\n")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
