#!/usr/bin/env python3
"""
Detection efficiency of the 3SEQ-plus-grouping pipeline, from the simulated
benchmark, and what it implies for the real screen's event count.

    python3 scripts/24_detection_efficiency.py \
        --sim results/tables/recomb_sim_truth.csv \
        --out results/tables/recomb_detection_efficiency.csv

The simulation in `scripts/22_sim_recomb_truth.py` knows the true number of
recombination events, so the ratio of detected events to true
topology-changing recombinations is measurable rather than assumed. That ratio
is the pipeline's efficiency, and it is not a constant: it depends on how
densely events are packed along the genome, because two exchanges between the
same pair of lineages at nearby breakpoints collapse into one count.

Two things are computed here.

1. Efficiency as a function of true event density, per sample size and
   criterion. This is a direct measurement.

2. An inversion: given a detected count, what true count is consistent with
   it. The inversion interpolates linearly in log recombination rate between
   the simulated points and is reported with the bracketing simulated points
   so the interpolation can be judged rather than trusted. It is applied to
   the real screen's counts at the largest simulated sample size, and the
   extrapolation from that size to 933 genomes is NOT made here: the number
   reported is what a 300-genome screen detecting that many events implies,
   which is a lower bound on the 933-genome case because detection improves
   with n.

Replicates whose p-values were approximated (Hogan-Siegmund) are excluded:
those detections are not exact and so are not comparable with the real
screen, which had none.
"""

import argparse
import csv
import statistics as st
from collections import defaultdict
from pathlib import Path

CRITERIA = ["detected_bp_bin", "detected_bp_exact", "detected_parentpair_bp"]


def load(path):
    """
    Keep every replicate whose p-values were exact. A replicate that found no
    recombinant triplet at all is a genuine zero-detection outcome, not a
    failure, and dropping those would bias the low-recombination rows upward
    by throwing away the cases where the pipeline found nothing.
    """
    rows, dropped, zero = [], 0, 0
    for r in csv.DictReader(open(path)):
        if int(r["pvals_approximated"]) != 0:
            dropped += 1
            continue
        if r["status"] == "no_recombinant_triplets":
            zero += 1
        rows.append(r)
    return rows, dropped, zero


def summarise(rows):
    """Mean truth and detection per (rho, n)."""
    by = defaultdict(list)
    for r in rows:
        by[(float(r["rho_per_site"]), int(r["n"]))].append(r)
    out = []
    for (rho, n), g in sorted(by.items()):
        rec = {"rho_per_site": rho, "n": n, "replicates": len(g)}
        for col in ["true_re_events", "true_topology_changes"] + CRITERIA:
            vals = [float(x[col]) for x in g]
            rec[col] = round(st.fmean(vals), 2)
            rec[col + "_sd"] = round(st.stdev(vals), 2) if len(vals) > 1 else 0.0
        for col in CRITERIA:
            rec["eff_" + col] = (round(rec[col] / rec["true_topology_changes"], 3)
                                 if rec["true_topology_changes"] else None)
        out.append(rec)
    return out


def invert(summary, n, criterion, detected):
    """
    True topology-changing event count consistent with `detected`, by linear
    interpolation in log10(rho) between the two bracketing simulated points at
    sample size `n`. Returns None outside the simulated range, which is the
    honest answer rather than an extrapolation.
    """
    import math
    pts = sorted((s for s in summary if s["n"] == n), key=lambda s: s["rho_per_site"])
    for a, b in zip(pts, pts[1:]):
        if a[criterion] <= detected <= b[criterion]:
            span = b[criterion] - a[criterion]
            f = 0.0 if span == 0 else (detected - a[criterion]) / span
            la, lb = math.log10(a["rho_per_site"]), math.log10(b["rho_per_site"])
            return {
                "true_topology_changes": round(
                    a["true_topology_changes"]
                    + f * (b["true_topology_changes"] - a["true_topology_changes"]), 1),
                "true_re_events": round(
                    a["true_re_events"] + f * (b["true_re_events"] - a["true_re_events"]), 1),
                "rho_implied": 10 ** (la + f * (lb - la)),
                "bracket_lo_detected": a[criterion],
                "bracket_hi_detected": b[criterion],
                "bracket_lo_rho": a["rho_per_site"],
                "bracket_hi_rho": b["rho_per_site"],
            }
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim", default="results/tables/recomb_sim_truth.csv")
    ap.add_argument("--out", default="results/tables/recomb_detection_efficiency.csv")
    ap.add_argument("--observed", default="50,66",
                    help="real-screen event counts to invert, in the order "
                         "50 nt bin, exact signature")
    args = ap.parse_args()

    rows, dropped, zero = load(args.sim)
    print(f"simulated replicates used: {len(rows)}; dropped {dropped} for "
          f"approximated p-values; {zero} kept as genuine zero detections")
    summary = summarise(rows)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)

    print()
    print(f"{'rho':>9}{'n':>5}{'true_topo':>11}{'det_bin':>9}{'eff':>7}"
          f"{'det_exact':>11}{'eff':>7}")
    for s in summary:
        print(f"{s['rho_per_site']:>9.0e}{s['n']:>5}{s['true_topology_changes']:>11.1f}"
              f"{s['detected_bp_bin']:>9.1f}{s['eff_detected_bp_bin']:>7.2f}"
              f"{s['detected_bp_exact']:>11.1f}{s['eff_detected_bp_exact']:>7.2f}")

    n_max = max(s["n"] for s in summary)
    obs = [float(x) for x in args.observed.split(",")]
    print()
    print(f"Inversion at the largest simulated size, n = {n_max}:")
    inv_rows = []
    for detected, crit, label in zip(obs,
                                     ["detected_bp_bin", "detected_bp_exact"],
                                     ["50 nt bin", "exact signature"]):
        res = invert(summary, n_max, crit, detected)
        if res is None:
            print(f"  {label}: {detected:.0f} detected is outside the "
                  f"simulated range at n = {n_max}; no inversion reported")
            continue
        ratio = res["true_topology_changes"] / detected
        print(f"  {label}: {detected:.0f} detected implies about "
              f"{res['true_topology_changes']:.0f} true topology-changing "
              f"recombinations, a factor of {ratio:.1f}, bracketed by "
              f"simulated points at {res['bracket_lo_detected']:.1f} and "
              f"{res['bracket_hi_detected']:.1f} detected")
        inv_rows.append({"criterion": label, "n_simulated": n_max,
                         "detected": detected, **res,
                         "compression_factor": round(ratio, 2)})

    if inv_rows:
        inv_path = out.with_name(out.stem + "_inversion.csv")
        with open(inv_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(inv_rows[0].keys()))
            w.writeheader()
            w.writerows(inv_rows)
        print(f"\nwrote {out} and {inv_path}")
    else:
        print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
