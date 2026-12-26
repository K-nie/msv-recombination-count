#!/usr/bin/env python3
# 50b: scripts/50 with the boundary sweep corrected to the same GenBank convention as REGIONS.
# scripts/50 left SIR = (1230+delta, 1402-delta) and rep_side = (1403-delta, 2584) in the sweep block,
# i.e. the scripts/26 boundary, so its sweep disagreed with its own REGIONS by one column at every delta.
# Only changes vs 50: that sweep block, this header, and the docstring sentence about the 587 children.
# 50: scripts/26 re-run with SIR/rep_side boundaries taken from results/tables/msv_gene_annotation.csv (GenBank-derived): SIR 1230-1403, Rep starts 1404. Only change vs 26.
"""
Breakpoint enrichment in the small intergenic region (SIR), counted per
distinct recombination event, with a confidence interval and an explicit test.

    python3 scripts/26_sir_enrichment.py \
        --full  results/recombination_full/msv933_3seq_triplets.csv \
        --subset results/recombination_3seq_triplets.csv \
        --out   results/tables/sir_enrichment.csv

Three things this script settles.

1. The unit of counting. 3SEQ reports one best-supported triplet per
   recombinant child, so a single ancestral exchange inherited by a clade
   contributes one row per descendant. A per-triplet breakpoint histogram is
   pseudoreplicated: 587 of the 933 rows carry the MSV-B x MSV-G parent
   strain pair (they do not share one signature: the largest exact
   signature class holds 234 of them). Counts are therefore reported per distinct event at three
   collapsing levels (parent strain pair; pair plus 50-nt-binned breakpoint
   signature; pair plus exact signature), with the per-triplet figure kept
   only to show the size of the pseudoreplication.

2. The 192-versus-356 breakpoint-interval discrepancy between notes/02 and
   notes/16. 3SEQ writes alternative breakpoint signatures for a triplet as
   EXTRA TRAILING FIELDS of the same CSV row, not as comma-separated values
   inside the breakpoints field. Counting every alternative in the 96-genome
   file gives 178 signatures and 356 intervals; counting only the
   best-ranked signature of each of the 96 rows gives 192. Both numbers are
   reproduced here from the same file so the two notes can be reconciled.

3. The interval, not just the point estimate. Breakpoints are not
   independent observations: they come two to an event, and events sharing a
   parent pair share ancestry. The headline interval is therefore a cluster
   bootstrap that resamples whole events. A Clopper-Pearson interval, which
   assumes independent breakpoints, is reported alongside to show how much
   the clustering costs.

Positional uncertainty is handled two ways: the midpoint of each 3SEQ
breakpoint confidence interval (headline) and a uniform spread of unit weight
across the interval (sensitivity). Region boundaries are alignment columns
taken from the gene coordinates used elsewhere in this repository
(scripts/extract_genes.py, notes/06), not re-derived here, and the SIR
boundary is swept +-25 nt as a sensitivity check.
"""

import argparse
import csv
import random
import re

import numpy as np
from scipy.stats import binomtest
from collections import Counter, defaultdict

L = 2778  # alignment length, data/processed/msv_935.aln.fasta

# 1-based inclusive alignment columns. MP 173-484 (+), CP 494-1229 (+),
# Rep exon 2 begins at 1403 and RepA ends at 2584 (-), both from
# scripts/extract_genes.py. Everything outside the two coding blocks is
# intergenic: the long intergenic region wraps the origin.
REGIONS = {
    "capsid_side": [(173, 1229)],          # MP + CP, virion sense
    "SIR":         [(1230, 1403)],         # small intergenic region
    "rep_side":    [(1404, 2584)],         # Rep / RepA, complementary sense
    "LIR_origin":  [(2585, 2778), (1, 172)],
}
STRAIN_RE = re.compile(r"^(MSV[A-Z]|unassigned)$")


def region_lengths(regions):
    return {k: sum(b - a + 1 for a, b in v) for k, v in regions.items()}


def region_of(pos, regions):
    for name, spans in regions.items():
        for a, b in spans:
            if a <= pos <= b:
                return name
    return None


def strain_of(header):
    for field in header.split("_"):
        if STRAIN_RE.match(field):
            return field
    return "unknown"


def read_triplets(path):
    """
    One record per 3SEQ row. `signatures` holds every alternative breakpoint
    signature as a list of (lo, hi) interval pairs; the first is the
    best-ranked one. Alternatives are extra trailing fields of the row.
    """
    rows = list(csv.reader(open(path)))
    hdr = rows[0]
    i_p, i_q, i_c = hdr.index("P_ACCNUM"), hdr.index("Q_ACCNUM"), hdr.index("C_ACCNUM")
    i_bp = hdr.index("breakpoints")
    out = []
    for r in rows[1:]:
        sigs = []
        for cell in r[i_bp:]:
            cell = cell.strip()
            if not cell:
                continue
            ivs = []
            for part in cell.split("&"):
                a, b = part.strip().split("-")
                ivs.append((int(a), int(b)))
            sigs.append(ivs)
        out.append({
            "p": strain_of(r[i_p]), "q": strain_of(r[i_q]),
            "child": r[i_c], "signatures": sigs,
        })
    return out


def event_key(rec, level, tol=50):
    pair = tuple(sorted((rec["p"], rec["q"])))
    ivs = rec["signatures"][0]
    mids = tuple(round((a + b) / 2) for a, b in ivs)
    if level == "strain_pair":
        return pair
    if level == "strain_pair_bp":
        return pair + tuple(int(m // tol * tol) for m in mids)
    if level == "signature_exact":
        return pair + tuple(x for iv in ivs for x in iv)
    raise ValueError(level)


def collapse(recs, level, tol=50):
    """One representative (the first row seen) per distinct event."""
    seen = {}
    for rec in recs:
        k = event_key(rec, level, tol)
        if k not in seen:
            seen[k] = rec
    return list(seen.values())


def breakpoint_weights(recs, regions, spread=False):
    """
    Region weights from the best-ranked signature of each record. Midpoint
    placement puts weight 1 on one region; spread placement divides each
    interval's unit weight over the columns it covers.
    Returns (per-region totals, per-record region weight dicts).
    """
    per_record = []
    for rec in recs:
        w = defaultdict(float)
        for a, b in rec["signatures"][0]:
            if not spread:
                reg = region_of(round((a + b) / 2), regions)
                if reg:
                    w[reg] += 1.0
            else:
                cols = list(range(a, b + 1))
                for pos in cols:
                    reg = region_of(pos, regions)
                    if reg:
                        w[reg] += 1.0 / len(cols)
        per_record.append(dict(w))
    tot = defaultdict(float)
    for w in per_record:
        for k, v in w.items():
            tot[k] += v
    return dict(tot), per_record


def clopper_pearson(k, n, alpha=0.05):
    """Exact (Clopper-Pearson) interval for a binomial proportion."""
    if n == 0:
        return (0.0, 1.0)
    return tuple(binomtest(int(k), int(n)).proportion_ci(1 - alpha, method="exact"))


def binom_test_greater(k, n, p0):
    """One-sided exact binomial p-value, P(X >= k)."""
    return binomtest(int(k), int(n), p0, alternative="greater").pvalue


def chisq_mc(obs, exp_p, reps=20000, seed=7):
    """
    Multinomial goodness of fit against the length-proportional expectation,
    with a Monte Carlo p-value because some expected counts fall below 5.
    """
    rng = np.random.default_rng(seed)
    names = list(obs)
    o = np.array([obs[k] for k in names], dtype=float)
    n = int(round(o.sum()))
    p = np.array([exp_p[k] for k in names], dtype=float)
    e = n * p

    def stat(c):
        return float(np.sum((c - e) ** 2 / e))

    s0 = stat(o)
    draws = rng.multinomial(n, p, size=reps).astype(float)
    sims = np.sum((draws - e) ** 2 / e, axis=1)
    pmc = (np.sum(sims >= s0 - 1e-9) + 1) / (reps + 1)
    return s0, float(pmc)


def cluster_bootstrap_fold(per_record, exp_frac, region="SIR", reps=10000, seed=11):
    """
    Resample whole events with replacement; the fold enrichment of `region`
    is recomputed each time. This propagates both the pairing of breakpoints
    within an event and the variation between events.
    """
    rng = random.Random(seed)
    m = len(per_record)
    vals = []
    for _ in range(reps):
        tot = 0.0
        hit = 0.0
        for _ in range(m):
            w = per_record[rng.randrange(m)]
            s = sum(w.values())
            tot += s
            hit += w.get(region, 0.0)
        if tot > 0:
            vals.append((hit / tot) / exp_frac)
    vals.sort()
    lo = vals[int(0.025 * len(vals))]
    hi = vals[int(0.975 * len(vals)) - 1]
    return lo, hi


def informative_sites(path, regions):
    """
    Per-region counts of polymorphic and of informative columns.

    3SEQ's statistic walks sites where the three sequences of a triplet are
    not all equal, so its power to place a breakpoint is not uniform along
    the genome: it is a function of how many informative columns surround the
    position. A length-proportional null ignores that. "Informative" here is
    a column with at least two A/C/G/T states whose minor state is present in
    at least two sequences, the usual parsimony-informative definition; the
    looser polymorphic count is reported too.
    """
    seqs = []
    cur = []
    for line in open(path):
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
                cur = []
        else:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    arr = np.frombuffer("".join(seqs).upper().encode(), dtype="S1").reshape(len(seqs), -1)
    poly = np.zeros(arr.shape[1], dtype=bool)
    info = np.zeros(arr.shape[1], dtype=bool)
    for j in range(arr.shape[1]):
        col = arr[:, j]
        counts = [int((col == b).sum()) for b in [b"A", b"C", b"G", b"T"]]
        counts = sorted((c for c in counts if c > 0), reverse=True)
        poly[j] = len(counts) >= 2
        info[j] = len(counts) >= 2 and counts[1] >= 2
    out = {}
    for name, spans in regions.items():
        idx = np.concatenate([np.arange(a - 1, b) for a, b in spans])
        out[name] = {"polymorphic": int(poly[idx].sum()),
                     "informative": int(info[idx].sum()),
                     "nt": len(idx)}
    return out, int(poly.sum()), int(info.sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", required=True)
    ap.add_argument("--subset", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--alignment", default=None,
                    help="alignment FASTA; enables the informative-site null")
    ap.add_argument("--reps", type=int, default=10000)
    a = ap.parse_args()

    lens = region_lengths(REGIONS)
    assert sum(lens.values()) == L, lens
    exp_p = {k: v / L for k, v in lens.items()}
    print("region lengths (alignment columns, L = %d):" % L)
    for k in REGIONS:
        print("  %-12s %5d nt  %5.2f%%" % (k, lens[k], 100 * exp_p[k]))

    site_null = None
    if a.alignment:
        site_null, n_poly, n_info = informative_sites(a.alignment, REGIONS)
        print("\ninformative-site null (alignment columns):")
        for k in REGIONS:
            d = site_null[k]
            print("  %-12s %5d nt  %4d polymorphic  %4d informative  "
                  "(%.2f%% of informative columns)"
                  % (k, d["nt"], d["polymorphic"], d["informative"],
                     100 * d["informative"] / n_info))
        print("  total %d polymorphic, %d informative" % (n_poly, n_info))

    full = read_triplets(a.full)
    subset = read_triplets(a.subset)
    print("\n3SEQ rows: full %d, subset %d" % (len(full), len(subset)))
    print("alternative signatures: full %d, subset %d (intervals %d and %d)"
          % (sum(len(r["signatures"]) for r in full),
             sum(len(r["signatures"]) for r in subset),
             2 * sum(len(r["signatures"]) for r in full),
             2 * sum(len(r["signatures"]) for r in subset)))

    rows = []
    for scope, recs in [("933_full", full), ("96_subset", subset)]:
        for level in ["triplet", "strain_pair", "strain_pair_bp", "signature_exact"]:
            units = recs if level == "triplet" else collapse(recs, level)
            for spread in [False, True]:
                tot, per_rec = breakpoint_weights(units, REGIONS, spread=spread)
                n_bp = round(sum(tot.values()))
                counts = {k: tot.get(k, 0.0) for k in REGIONS}
                k_sir = counts["SIR"]
                frac = k_sir / sum(counts.values())
                fold = frac / exp_p["SIR"]
                cp_lo, cp_hi = clopper_pearson(int(round(k_sir)), n_bp)
                pval = binom_test_greater(int(round(k_sir)), n_bp, exp_p["SIR"])
                chi, pmc = chisq_mc({k: round(v) for k, v in counts.items()}, exp_p,
                                    reps=5000)
                bs_lo, bs_hi = cluster_bootstrap_fold(per_rec, exp_p["SIR"],
                                                      reps=a.reps)
                extra = {}
                if site_null:
                    tot_info = sum(site_null[k]["informative"] for k in REGIONS)
                    p_info = site_null["SIR"]["informative"] / tot_info
                    frac_i = k_sir / sum(counts.values())
                    extra = {
                        "sir_fold_vs_informative": round(frac_i / p_info, 3),
                        "binom_p_vs_informative": "%.3g" % binom_test_greater(
                            int(round(k_sir)), n_bp, p_info),
                        "boot_lo_vs_informative": round(cluster_bootstrap_fold(
                            per_rec, p_info, reps=2000)[0], 3),
                        "boot_hi_vs_informative": round(cluster_bootstrap_fold(
                            per_rec, p_info, reps=2000)[1], 3),
                    }
                rows.append({
                    "scope": scope, "unit": level,
                    "placement": "interval_spread" if spread else "midpoint",
                    "n_events": len(units), "n_breakpoints": n_bp,
                    "sir_breakpoints": round(k_sir, 2),
                    "sir_fraction": round(frac, 4),
                    "sir_fold": round(fold, 3),
                    "sir_fold_cluster_boot_lo": round(bs_lo, 3),
                    "sir_fold_cluster_boot_hi": round(bs_hi, 3),
                    "sir_fold_clopper_lo": round(cp_lo / exp_p["SIR"], 3),
                    "sir_fold_clopper_hi": round(cp_hi / exp_p["SIR"], 3),
                    "binom_p_one_sided": "%.3g" % pval,
                    "chisq_4region": round(chi, 2),
                    "chisq_p_mc": "%.4g" % pmc,
                    **{"fold_" + k: round((counts[k] / sum(counts.values())) / exp_p[k], 3)
                       for k in REGIONS},
                    **extra,
                })

    # Reproduce notes/02's 356-interval parse: every alternative signature of
    # every triplet, which is what that note counted.
    alt_rows = []
    for scope, recs in [("96_subset", subset), ("933_full", full)]:
        tot = defaultdict(float)
        n_iv = 0
        for rec in recs:
            for sig in rec["signatures"]:
                for lo, hi in sig:
                    n_iv += 1
                    reg = region_of(round((lo + hi) / 2), REGIONS)
                    if reg:
                        tot[reg] += 1
        frac = tot["SIR"] / n_iv
        alt_rows.append({"scope": scope, "parse": "all_alternative_signatures",
                         "n_intervals": n_iv, "sir_breakpoints": int(tot["SIR"]),
                         "sir_fraction": round(frac, 4),
                         "sir_fold": round(frac / exp_p["SIR"], 3)})
    print("\nnotes/02-style parse (every alternative signature, per triplet):")
    for r in alt_rows:
        print("  %-10s %4d intervals, %3d in SIR = %.1f%%, fold %.2f"
              % (r["scope"], r["n_intervals"], r["sir_breakpoints"],
                 100 * r["sir_fraction"], r["sir_fold"]))

    # SIR boundary sweep, headline unit only
    sweep = []
    for delta in [-25, -10, 0, 10, 25]:
        reg = {
            "capsid_side": [(173, 1229 + delta)],
            "SIR": [(1230 + delta, 1403 - delta)],
            "rep_side": [(1404 - delta, 2584)],
            "LIR_origin": [(2585, 2778), (1, 172)],
        }
        lens_d = region_lengths(reg)
        ep = lens_d["SIR"] / L
        for level in ["strain_pair_bp", "signature_exact"]:
            units = collapse(full, level)
            tot, per_rec = breakpoint_weights(units, reg)
            n_bp = round(sum(tot.values()))
            fold = (tot.get("SIR", 0) / n_bp) / ep
            bs = cluster_bootstrap_fold(per_rec, ep, reps=2000)
            sweep.append({"delta_nt": delta, "sir_nt": lens_d["SIR"], "unit": level,
                          "sir_breakpoints": round(tot.get("SIR", 0), 1),
                          "n_breakpoints": n_bp, "sir_fold": round(fold, 3),
                          "boot_lo": round(bs[0], 3), "boot_hi": round(bs[1], 3)})

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    alt_path = a.out.replace(".csv", "_alt_parse.csv")
    with open(alt_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(alt_rows[0]))
        w.writeheader()
        w.writerows(alt_rows)
    sweep_path = a.out.replace(".csv", "_boundary_sweep.csv")
    with open(sweep_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(sweep[0]))
        w.writeheader()
        w.writerows(sweep)

    print("\n%-10s %-15s %-15s %6s %6s %6s %6s  %-18s %-18s %10s"
          % ("scope", "unit", "placement", "events", "bp", "SIR", "fold",
             "cluster boot 95%", "Clopper 95%", "binom p"))
    for r in rows:
        print("%-10s %-15s %-15s %6d %6d %6.1f %6.2f  %-18s %-18s %10s"
              % (r["scope"], r["unit"], r["placement"], r["n_events"],
                 r["n_breakpoints"], r["sir_breakpoints"], r["sir_fold"],
                 "%.2f-%.2f" % (r["sir_fold_cluster_boot_lo"], r["sir_fold_cluster_boot_hi"]),
                 "%.2f-%.2f" % (r["sir_fold_clopper_lo"], r["sir_fold_clopper_hi"]),
                 r["binom_p_one_sided"]))
    if site_null:
        print("\nSIR enrichment against the informative-site null:")
        for r in rows:
            if r["placement"] == "midpoint":
                print("  %-10s %-15s fold %5.2f (%.2f-%.2f)  p = %s"
                      % (r["scope"], r["unit"], r["sir_fold_vs_informative"],
                         r["boot_lo_vs_informative"], r["boot_hi_vs_informative"],
                         r["binom_p_vs_informative"]))

    print("\nfold enrichment by region (midpoint placement):")
    for r in rows:
        if r["placement"] != "midpoint":
            continue
        print("  %-10s %-15s " % (r["scope"], r["unit"])
              + "  ".join("%s %.2f" % (k, r["fold_" + k]) for k in REGIONS))
    print("\nSIR boundary sweep:")
    for s in sweep:
        print("  delta %+3d  SIR %3d nt  %-15s %5.1f/%3d  fold %5.2f  (%.2f-%.2f)"
              % (s["delta_nt"], s["sir_nt"], s["unit"], s["sir_breakpoints"],
                 s["n_breakpoints"], s["sir_fold"], s["boot_lo"], s["boot_hi"]))
    print("\nwrote %s, %s and %s" % (a.out, alt_path, sweep_path))


if __name__ == "__main__":
    main()
