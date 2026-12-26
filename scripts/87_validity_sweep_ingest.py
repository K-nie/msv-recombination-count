#!/usr/bin/env python3
"""
Fold the validity-sweep screens (scripts/86, cluster/validity_sweep) into one
truth table per scenario, in the column layout scripts/84 reads.

Collapsing is scripts/22's group(), imported rather than copied, so these
counts are the same function of the same rec.csv as every other replicate.
A tag with no "Log saved" in its 3SEQ log is written as status=missing (not
zero); a screen that needed approximated p-values keeps its count but carries
pvals_approximated > 0, and scripts/84 drops it.

    ~/miniconda3/envs/slim_env/bin/python scripts/87_validity_sweep_ingest.py \
        --dir results/validity_sweep --out-prefix results/tables/validity_sweep
"""

import argparse
import csv
import importlib.util
import json
import re
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("s22", HERE / "22_sim_recomb_truth.py")
s22 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s22)

COLS = ["scenario", "n", "rho_per_site", "mu_per_site", "demes", "replicate",
        "seed", "mean_pairwise_divergence", "segregating_sites",
        "true_re_events", "true_topology_changes", "polymorphic_columns",
        "triplets", "triplets_used", "detected_bp_exact", "detected_bp_bin",
        "detected_parentpair", "detected_parentpair_bp", "top_class_rows",
        "singleton_signatures", "status", "pvals_approximated"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args()
    src = Path(a.dir)
    by = defaultdict(list)
    for tp in sorted(src.glob("v_*.truth.json")):
        tag = tp.name[:-len(".truth.json")]
        rec = json.loads(tp.read_text())
        run = src / tag
        log_p = run / f"{tag}.3s.log"
        log = log_p.read_text() if log_p.exists() else ""
        rec_csv = run / f"{tag}.3s.rec.csv"
        out = {k: rec.get(k) for k in COLS if k in rec}
        out["demes"] = 10 if rec.get("kind") == "island" else 1
        if "Log saved" not in log:
            out.update(status="missing", pvals_approximated=-1)
            by[rec["scenario"]].append(out)
            continue
        rows = list(csv.DictReader(open(rec_csv))) if rec_csv.exists() else []
        out.update(s22.group(rows, 50))
        sig = defaultdict(int)
        for r in rows:
            if s22.parse_bp(r["breakpoints"]) is not None:
                sig[r["breakpoints"].split(",")[0].strip()] += 1
        out["top_class_rows"] = max(sig.values()) if sig else 0
        out["singleton_signatures"] = sum(1 for v in sig.values() if v == 1)
        out["status"] = "ok" if rows else "no_recombinant_triplets"
        m = re.search(r"p-values approximated \(HS\) :\s+([0-9.e+]+)", log)
        out["pvals_approximated"] = int(float(m.group(1))) if m else -1
        by[rec["scenario"]].append(out)
    for sc, rows in sorted(by.items()):
        path = f"{a.out_prefix}_{sc}_truth.csv"
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=COLS)
            w.writeheader()
            w.writerows(rows)
        st = defaultdict(int)
        for r in rows:
            key = r["status"] if r["status"] != "ok" or r["pvals_approximated"] == 0 \
                else "ok_but_approx_p"
            st[key] += 1
        print(f"{sc:15s} {dict(st)} -> {path}")


if __name__ == "__main__":
    main()
