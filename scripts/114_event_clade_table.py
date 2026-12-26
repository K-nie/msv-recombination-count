#!/usr/bin/env python3
"""
Build the per-event table the clade-aware breakpoint tests run on.

Why this exists. Table 5 and Figure 8 collapse the screen's 933 rows to
distinct events, which removes the pseudoreplication a clade causes at the
sequence level: an event carried by 587 genomes is counted once. The tests then
treat those distinct events as independent units. Events are not independent of
each other. Two nested events in the same clade share ancestry, and nothing in
the manuscript tested whether that matters.

This script writes the table. scripts/115 runs the tests on it.

Nothing here re-derives the published quantities. scripts/50b is imported, so
the region map, the breakpoint parsing, the midpoint placement and the
informative-site density are the same functions that produced the published
fold, exactly as scripts/106 imports them. The one thing this script adds is
the carrier set of each event, which collapse() discards because it keeps only
the first representative row.

Outputs
  results/tables/event_clade_table_<level>.csv
      one row per distinct event: its two breakpoint midpoints, how many of its
      two breakpoints fall in the SIR, and the accessions carrying it.
  results/tables/event_clade_constants_<level>.csv
      p0 under each null, the alignment length, and the observed fold, so
      scripts/115 recomputes the fold on a resampled event set without
      reimplementing it.

Run
  python scripts/114_event_clade_table.py --level strain_pair_bp
  python scripts/114_event_clade_table.py --level signature_exact
"""
import argparse
import csv
import importlib.util
from collections import OrderedDict
from pathlib import Path

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--level", default="strain_pair_bp",
                choices=["strain_pair_bp", "signature_exact"])
ap.add_argument("--tol", type=int, default=50)
ARGS = ap.parse_args()

FULL = "results/recombination_full/msv933_3seq_triplets.csv"
ALN = "data/processed/msv_935.aln.fasta"

spec = importlib.util.spec_from_file_location(
    "s50b", Path("scripts/50b_sir_enrichment_genbank_coords.py"))
s50b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s50b)
L = s50b.L
REGIONS = s50b.REGIONS

# Every row, grouped by the same event key collapse() uses. collapse() keeps
# the first row per key, so taking the first member of each group here gives
# the identical representative, and therefore the identical breakpoints.
rows = s50b.read_triplets(FULL)
groups = OrderedDict()
for rec in rows:
    groups.setdefault(s50b.event_key(rec, ARGS.level, ARGS.tol), []).append(rec)

reps = [g[0] for g in groups.values()]
check = s50b.collapse(rows, ARGS.level, tol=ARGS.tol)
assert len(reps) == len(check), (len(reps), len(check))
for a, b in zip(reps, check):
    assert a["signatures"][0] == b["signatures"][0] and a["child"] == b["child"]

# The published per-event region weights, from scripts/50b itself.
tot, per_record = s50b.breakpoint_weights(reps, REGIONS, spread=False)
site_null, _, _ = s50b.informative_sites(ALN, REGIONS)

# Per-column informative indicator, by scripts/106's definition, cross-checked
# against scripts/50b's own per-region totals before it is used.
seqs, cur = [], []
for line in open(ALN):
    if line.startswith(">"):
        if cur:
            seqs.append("".join(cur))
            cur = []
    else:
        cur.append(line.strip())
if cur:
    seqs.append("".join(cur))
arr = np.frombuffer("".join(seqs).upper().encode(), dtype="S1").reshape(len(seqs), -1)
assert arr.shape[1] == L, arr.shape
info = np.zeros(L, dtype=bool)
for j in range(L):
    col = arr[:, j]
    counts = sorted((int((col == b).sum()) for b in (b"A", b"C", b"G", b"T")),
                    reverse=True)
    counts = [c for c in counts if c > 0]
    info[j] = len(counts) >= 2 and counts[1] >= 2
for name, spans in REGIONS.items():
    idx = np.concatenate([np.arange(a - 1, b) for a, b in spans])
    assert int(info[idx].sum()) == site_null[name]["informative"], name

col_w = info.astype(float)
col_w = col_w / col_w.sum()
in_sir = np.zeros(L, dtype=bool)
for a, b in REGIONS["SIR"]:
    in_sir[a - 1:b] = True
p0_site = float(col_w[in_sir].sum())
p0_len = float(in_sir.sum()) / L

out_rows = []
for rep, w, members in zip(reps, per_record, groups.values()):
    mids = [int(round((a + b) / 2)) for a, b in rep["signatures"][0]]
    assert len(mids) == 2, mids
    carriers = sorted({m["child"] for m in members})
    out_rows.append({
        "event_id": "|".join(str(x) for x in s50b.event_key(rep, ARGS.level, ARGS.tol)),
        "bp1": mids[0],
        "bp2": mids[1],
        "sir_hits": int(in_sir[mids[0] - 1]) + int(in_sir[mids[1] - 1]),
        "n_carriers": len(carriers),
        "carriers": ";".join(carriers),
    })

# The SIR hit count has to agree with scripts/50b's own region weighting, or the
# resampling below would not be resampling the published statistic.
assert sum(r["sir_hits"] for r in out_rows) == int(round(tot.get("SIR", 0.0)))
placed = sum(sum(w.values()) for w in per_record)
obs_sir = sum(w.get("SIR", 0.0) for w in per_record)

Path("results/tables").mkdir(parents=True, exist_ok=True)
ev_path = f"results/tables/event_clade_table_{ARGS.level}.csv"
with open(ev_path, "w", newline="") as fh:
    wtr = csv.DictWriter(fh, fieldnames=list(out_rows[0]))
    wtr.writeheader()
    wtr.writerows(out_rows)

const = {
    "level": ARGS.level,
    "events": len(out_rows),
    "breakpoints": int(placed),
    "sir_breakpoints": int(obs_sir),
    "alignment_length": L,
    "p0_informative_site": round(p0_site, 6),
    "p0_length": round(p0_len, 6),
    "fold_informative_site": round((obs_sir / placed) / p0_site, 4),
    "fold_length": round((obs_sir / placed) / p0_len, 4),
    "carriers_total": sum(r["n_carriers"] for r in out_rows),
}
c_path = f"results/tables/event_clade_constants_{ARGS.level}.csv"
with open(c_path, "w", newline="") as fh:
    wtr = csv.DictWriter(fh, fieldnames=list(const))
    wtr.writeheader()
    wtr.writerow(const)

print(ev_path)
print(c_path)
for k, v in const.items():
    print(f"  {k}: {v}")
