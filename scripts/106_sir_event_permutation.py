#!/usr/bin/env python3
"""
Event-level permutation test for the SIR breakpoint enrichment.

Implements, without deviation, the specification committed beforehand in
manuscript/v42/43_A2_event_level_test_spec.md (finding A2 of the round-1
review: the reported P comes from a binomial on 132 breakpoints while the
interval resamples 66 whole events, because the breakpoints of one event are
not independent).

Unit: the distinct exact-signature event. Statistic: SIR fold enrichment.
Null: the informative-site null, with each event relocated as a rigid unit on
the circular genome so its two breakpoints keep their observed separation.
One-sided, R = 10,000, seed 20261215, add-one P.

scripts/50b is imported rather than copied, so the region map, the weighting
and the informative-site density are the same functions that produced the
published fold.

Added 2026-12-15, AFTER the exact-signature run reported in
manuscript/v42/43_A2_event_level_test_spec.md: --level selects the event
definition. The exact-signature run (66 events) was the pre-registered one; it
targeted the wrong unit, because the claim in the abstract and §3.4 is at the
50-nt class level (50 events). The procedure, null, permutation count and seed
are unchanged; only the collapsing level differs.

    python scripts/106_sir_event_permutation.py [--level signature_exact|strain_pair_bp]
"""
import csv, importlib.util
from pathlib import Path
import numpy as np

import argparse
ap = argparse.ArgumentParser(); ap.add_argument("--level", default="signature_exact")
ap.add_argument("--out", default="results/tables/sir_event_permutation.csv")
ARGS = ap.parse_args()
SEED, R = 20261215, 10000
FULL = "results/recombination_full/msv933_3seq_triplets.csv"
ALN = "data/processed/msv_935.aln.fasta"

spec = importlib.util.spec_from_file_location("s50b", Path("scripts/50b_sir_enrichment_genbank_coords.py"))
s50b = importlib.util.module_from_spec(spec); spec.loader.exec_module(s50b)
L = s50b.L
REGIONS = s50b.REGIONS

recs = s50b.collapse(s50b.read_triplets(FULL), ARGS.level, tol=50)
tot, per_record = s50b.breakpoint_weights(recs, REGIONS, spread=False)
site_null, _, _ = s50b.informative_sites(ALN, REGIONS)
lens = s50b.region_lengths(REGIONS)

# the two breakpoint midpoints of each event, as columns
events = []
for rec in recs:
    mids = [int(round((a + b) / 2)) for a, b in rec["signatures"][0]]
    if len(mids) == 2:
        events.append(tuple(mids))
assert len(events) == len(recs), (len(events), len(recs))

# per-column informative indicator, by the same definition and the same
# upper-casing as informative_sites() in scripts/50b
seqs, cur = [], []
for line in open(ALN):
    if line.startswith(">"):
        if cur: seqs.append("".join(cur)); cur = []
    else: cur.append(line.strip())
if cur: seqs.append("".join(cur))
arr = np.frombuffer("".join(seqs).upper().encode(), dtype="S1").reshape(len(seqs), -1)
assert arr.shape[1] == L, arr.shape
info = np.zeros(L, dtype=bool)
for j in range(L):
    col = arr[:, j]
    counts = sorted((int((col == b).sum()) for b in (b"A", b"C", b"G", b"T")), reverse=True)
    counts = [c for c in counts if c > 0]
    info[j] = len(counts) >= 2 and counts[1] >= 2
# cross-check against scripts/50b's own per-region totals
for name, spans in REGIONS.items():
    idx = np.concatenate([np.arange(a - 1, b) for a, b in spans])
    assert int(info[idx].sum()) == site_null[name]["informative"], name
col_w = info.astype(float); col_w = col_w / col_w.sum()

in_sir = np.zeros(L, dtype=bool)
for a, b in REGIONS["SIR"]:
    in_sir[a - 1:b] = True
p0_site = float(col_w[in_sir].sum())
p0_len = float(in_sir.sum()) / L

placed = sum(sum(w.values()) for w in per_record)
obs_sir = sum(w.get("SIR", 0.0) for w in per_record)
fold_obs_site = (obs_sir / placed) / p0_site
fold_obs_len = (obs_sir / placed) / p0_len

rng = np.random.default_rng(SEED)
offsets = np.array([(b - a) % L for a, b in events])
n_ev = len(events)
cols = np.arange(L)

def permute(weights, p0):
    hits = np.empty(R)
    for r in range(R):
        anchor = rng.choice(cols, size=n_ev, p=weights)
        flip = rng.random(n_ev) < 0.5
        off = np.where(flip, -offsets, offsets)
        partner = (anchor + off) % L
        k = int(in_sir[anchor].sum() + in_sir[partner].sum())
        hits[r] = (k / (2 * n_ev)) / p0
    return hits

fold_site = permute(col_w, p0_site)
fold_len = permute(np.full(L, 1.0 / L), p0_len)
p_site = (1 + int((fold_site >= fold_obs_site).sum())) / (1 + R)
p_len = (1 + int((fold_len >= fold_obs_len).sum())) / (1 + R)

rows = [
    {"level": ARGS.level, "null": "informative_site (primary)", "events": n_ev, "breakpoints": int(placed),
     "sir_breakpoints": int(obs_sir), "expected_share": round(p0_site, 5),
     "fold_observed": round(fold_obs_site, 3), "permutations": R, "seed": SEED,
     "P_event_permutation": round(p_site, 5),
     "fold_over_null_median": round(fold_obs_site / float(np.median(fold_site)), 3),
     "null_fold_median": round(float(np.median(fold_site)), 3),
     "null_fold_p95": round(float(np.quantile(fold_site, 0.95)), 3)},
    {"level": ARGS.level, "null": "length (secondary, descriptive)", "events": n_ev, "breakpoints": int(placed),
     "sir_breakpoints": int(obs_sir), "expected_share": round(p0_len, 5),
     "fold_observed": round(fold_obs_len, 3), "permutations": R, "seed": SEED,
     "P_event_permutation": round(p_len, 5),
     "fold_over_null_median": round(fold_obs_len / float(np.median(fold_len)), 3),
     "null_fold_median": round(float(np.median(fold_len)), 3),
     "null_fold_p95": round(float(np.quantile(fold_len, 0.95)), 3)},
]
with open(ARGS.out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows: print(r)
print("wrote", ARGS.out)
