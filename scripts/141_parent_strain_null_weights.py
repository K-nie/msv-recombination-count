#!/usr/bin/env python3
# 141: per-column weights for the parent-strain null, for the window scan.
#
# scripts/63 draws every permuted breakpoint from one column-weight vector. The
# parent-strain analogue of that vector is the mixture over classes: each class
# contributes its own breakpoint count, spread over the columns at which two
# genomes of its parent strains differ. Writes one weight per alignment column.
import csv, random, collections, argparse

L_ALN, NPAIR = 2778, 40


def strain_of(h):
    for p in h.split("_"):
        if p.upper().startswith("MSV"):
            return p.upper()
    return "NA"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alignment", required=True)
    ap.add_argument("--triplets", required=True)
    ap.add_argument("--criterion", default="signature_exact")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    seqs, name, buf = {}, None, []
    for line in open(a.alignment, encoding="utf-8"):
        line = line.rstrip()
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    seqs[name] = "".join(buf).upper()
    bystrain = collections.defaultdict(list)
    for k in seqs:
        bystrain[strain_of(k)].append(k)

    rows = list(csv.DictReader(open(a.triplets, encoding="utf-8")))
    seen = {}
    for r in rows:
        ivs = [tuple(int(x) for x in p.strip().split("-")) for p in r["breakpoints"].split("&")]
        pair = tuple(sorted((strain_of(r["P_ACCNUM"]), strain_of(r["Q_ACCNUM"]))))
        if a.criterion == "bp_bin_50nt":
            key = pair + tuple(int(round((x + b) / 2) // 50 * 50) for x, b in ivs)
        else:
            key = pair + tuple(x for iv in ivs for x in iv)
        if key not in seen:
            seen[key] = {"sp": strain_of(r["P_ACCNUM"]), "sq": strain_of(r["Q_ACCNUM"]),
                         "nbp": len(ivs)}
    units = list(seen.values())

    rng = random.Random(5)
    pools = {}
    w = [0.0] * (L_ALN + 1)
    for u in units:
        key = (u["sp"], u["sq"])
        if key not in pools:
            counts = [0] * (L_ALN + 1)
            n = 0
            for _ in range(NPAIR):
                x, y = rng.choice(bystrain[key[0]]), rng.choice(bystrain[key[1]])
                if x == y:
                    continue
                P, Q = seqs[x], seqs[y]
                for i in range(L_ALN):
                    if P[i] in "ACGT" and Q[i] in "ACGT" and P[i] != Q[i]:
                        counts[i + 1] += 1
                        n += 1
            pools[key] = (counts, n)
        counts, n = pools[key]
        if n:
            for c in range(1, L_ALN + 1):
                w[c] += u["nbp"] * counts[c] / n

    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        wr = csv.writer(fh)
        wr.writerow(["column", "weight"])
        for c in range(1, L_ALN + 1):
            wr.writerow([c, round(w[c], 8)])
    tot = sum(w[1:])
    sir = sum(w[1230:1404])
    print("columns %d, total weight %.2f, SIR share %.4f%%, classes %d"
          % (L_ALN, tot, 100 * sir / tot, len(units)))
    print("wrote %s" % a.out)


main()
