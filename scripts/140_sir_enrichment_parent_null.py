#!/usr/bin/env python3
# 140: breakpoint enrichment under the null the Methods describe.
#
# scripts/50 placed breakpoints in proportion to the density of
# parsimony-informative columns computed over all 933 genomes. That is a proxy.
# 3SEQ locates a breakpoint by walking the sites at which the sequences of a
# triplet differ, so the quantity that governs its positional power is the
# density of sites at which a class's own two candidate parents differ. The two
# are not interchangeable: the SIR holds 7.89% of genome-wide informative
# columns but 9.46% of the sites separating two genomes of the parent strains.
#
# Three nested nulls are reported.
#   length          breakpoints uniform along the alignment
#   informative     genome-wide parsimony-informative columns (scripts/50)
#   parent strain   sites at which two genomes of the class's own parent strains
#                   differ, averaged over NPAIR random such pairs
#
# A fourth null, conditioning on the specific pair 3SEQ selected, is reported as
# a conservative bound only. Those pairs are 1.12x richer in SIR-differing sites
# than random pairs of the same strains, so conditioning on them absorbs part of
# the signal being measured.
import csv, json, random, collections, argparse
from pathlib import Path

REGIONS = {"capsid side": [(495, 1229)], "SIR": [(1230, 1403)],
           "rep side": [(1404, 2584)], "LIR + origin": [(1, 172), (2585, 2778)]}
L_ALN, NPAIR, BOOT, PERM = 2778, 40, 10000, 2000


def strain_of(header):
    for part in header.split("_"):
        if part.upper().startswith("MSV"):
            return part.upper()
    return "NA"


def read_alignment(path):
    seqs, name, buf = {}, None, []
    for line in open(path, encoding="utf-8"):
        line = line.rstrip()
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    seqs[name] = "".join(buf).upper()
    return seqs


def read_classes(path, level, tol=50):
    rows = list(csv.DictReader(open(path, encoding="utf-8")))
    seen = {}
    for r in rows:
        ivs = [tuple(int(x) for x in p.strip().split("-"))
               for p in r["breakpoints"].split("&")]
        pair = tuple(sorted((strain_of(r["P_ACCNUM"]), strain_of(r["Q_ACCNUM"]))))
        if level == "parent_pair":
            key = pair
        elif level == "bp_bin_50nt":
            key = pair + tuple(int(round((a + b) / 2) // tol * tol) for a, b in ivs)
        else:
            key = pair + tuple(x for iv in ivs for x in iv)
        if level == "triplet":
            key = (r["P_ACCNUM"], r["Q_ACCNUM"], r["C_ACCNUM"])
        if key not in seen:
            seen[key] = {"sp": strain_of(r["P_ACCNUM"]), "sq": strain_of(r["Q_ACCNUM"]),
                         "p_acc": r["P_ACCNUM"], "q_acc": r["Q_ACCNUM"], "ivs": ivs}
    return list(seen.values())


def region_of(pos):
    for name, spans in REGIONS.items():
        for a, b in spans:
            if a <= pos <= b:
                return name
    return None


def differing_sites(seqs, a, b, cache):
    if (a, b) in cache:
        return cache[(a, b)]
    P, Q = seqs[a], seqs[b]
    sites = [i + 1 for i in range(len(P))
             if P[i] in "ACGT" and Q[i] in "ACGT" and P[i] != Q[i]]
    cache[(a, b)] = sites
    return sites


def strain_pool(seqs, bystrain, sp, sq, rng, cache, pcache):
    if (sp, sq) in pcache:
        return pcache[(sp, sq)]
    pool = []
    for _ in range(NPAIR):
        a, b = rng.choice(bystrain[sp]), rng.choice(bystrain[sq])
        if a != b:
            pool += differing_sites(seqs, a, b, cache)
    pcache[(sp, sq)] = pool or list(range(1, L_ALN + 1))
    return pcache[(sp, sq)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alignment", required=True)
    ap.add_argument("--triplets", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    seqs = read_alignment(a.alignment)
    bystrain = collections.defaultdict(list)
    for k in seqs:
        bystrain[strain_of(k)].append(k)
    cache, pcache = {}, {}
    rng = random.Random(5)

    sir_len = sum(b - x + 1 for x, b in REGIONS["SIR"])
    out = []
    for level in ("parent_pair", "bp_bin_50nt", "signature_exact", "triplet"):
        units = read_classes(a.triplets, level)
        per = [sum(1 for x, b in u["ivs"] if region_of(round((x + b) / 2)) == "SIR")
               for u in units]
        # interval-spread placement: each interval's unit weight split over its columns
        per_spread = []
        for u in units:
            w = 0.0
            for x, b in u["ivs"]:
                cols = list(range(x, b + 1))
                w += sum(1 for c in cols if region_of(c) == "SIR") / len(cols)
            per_spread.append(w)
        nbp = sum(len(u["ivs"]) for u in units)
        obs = sum(per)

        pools = [strain_pool(seqs, bystrain, u["sp"], u["sq"], rng, cache, pcache)
                 for u in units]
        p_parent = [sum(1 for s in pool if region_of(s) == "SIR") / len(pool)
                    for pool in pools]
        p_sel = []
        for u in units:
            s = differing_sites(seqs, u["p_acc"], u["q_acc"], cache)
            p_sel.append(sum(1 for x in s if region_of(x) == "SIR") / len(s) if s else 0.0)

        nulls = {"length": [sir_len / L_ALN] * len(units),
                 "informative": [102 / 1293] * len(units),
                 "parent_strain": p_parent,
                 "selected_pair": p_sel}

        for nm, pp in nulls.items():
            exp = sum(p * len(u["ivs"]) for p, u in zip(pp, units))
            rb = random.Random(11)
            folds = []
            idx = list(range(len(units)))
            for _ in range(BOOT):
                s = [rb.choice(idx) for _ in idx]
                o = sum(per[i] for i in s)
                e = sum(pp[i] * len(units[i]["ivs"]) for i in s)
                if e > 0:
                    folds.append(o / e)
            folds.sort()
            lo, hi = folds[int(.025 * len(folds))], folds[int(.975 * len(folds))]
            rb2 = random.Random(11)
            fs = []
            for _ in range(BOOT):
                t = [rb2.choice(idx) for _ in idx]
                o = sum(per_spread[i] for i in t)
                e = sum(pp[i] * len(units[i]["ivs"]) for i in t)
                if e > 0:
                    fs.append(o / e)
            fs.sort()
            slo, shi = fs[int(.025 * len(fs))], fs[int(.975 * len(fs))]

            # class-level permutation: relocate each class under this null
            rp = random.Random(7)
            ge = 0
            for _ in range(PERM):
                tot = 0
                for u, pool, prob in zip(units, pools, pp):
                    for _iv in u["ivs"]:
                        if nm in ("parent_strain",):
                            if region_of(rp.choice(pool)) == "SIR":
                                tot += 1
                        elif nm == "selected_pair":
                            s = differing_sites(seqs, u["p_acc"], u["q_acc"], cache)
                            if region_of(rp.choice(s)) == "SIR":
                                tot += 1
                        else:
                            if rp.random() < prob:
                                tot += 1
                if tot >= obs:
                    ge += 1
            out.append({"level": level, "null": nm, "units": len(units),
                        "breakpoints": nbp, "in_sir": obs,
                        "in_sir_spread": round(sum(per_spread), 2),
                        "fold_spread": round(sum(per_spread) / exp, 4),
                        "ci_lo_spread": round(slo, 4), "ci_hi_spread": round(shi, 4),
                        "expected": round(exp, 3), "fold": round(obs / exp, 4),
                        "ci_lo": round(lo, 4), "ci_hi": round(hi, 4),
                        "excludes_one": lo > 1,
                        "perm_p": round((1 + ge) / (1 + PERM), 5)})
            print("%-16s %-14s obs %3d exp %6.2f fold %.2f (%.2f-%.2f) P=%.4f %s"
                  % (level, nm, obs, exp, obs / exp, lo, hi,
                     (1 + ge) / (1 + PERM), "excludes 1" if lo > 1 else "spans 1"))

    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print("\nwrote %s" % a.out)


main()
