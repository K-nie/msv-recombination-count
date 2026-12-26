#!/usr/bin/env python3
"""
Fold the per-n design-rule screens (Condor 158086) into one truth table, in the
column layout scripts/84 reads.

Collapsing is scripts/22's group(), imported rather than copied, so these counts
are the same function of the same rec.csv as every other screen in this project.
This mirrors scripts/87, with the scenario column holding the subset size
(n100, n200, n400) and the draw carried through so a train/validation split by
draw can be applied downstream.

A tag with no "Log saved" in its 3SEQ log is written as status=missing (not
zero); a screen that needed approximated p-values keeps its count and carries
pvals_approximated > 0, which scripts/84 drops.

    ~/miniconda3/envs/slim_env/bin/python scripts/104_design_rule_ingest.py \
        --dir results/design_rule --out results/tables/design_rule_n_truth.csv
"""
import argparse, csv, importlib.util, json, re
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("s22", HERE / "22_sim_recomb_truth.py")
s22 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s22)

COLS = ["scenario", "draw", "tag", "n", "rho_per_site", "mu_per_site", "demes",
        "seed", "subsample_seed", "mean_pairwise_divergence",
        "true_re_events", "true_topology_changes", "parent_true_topology_changes",
        "polymorphic_columns", "triplets", "triplets_used",
        "detected_bp_exact", "detected_bp_bin",
        "detected_parentpair", "detected_parentpair_bp", "top_class_rows",
        "singleton_signatures", "status", "pvals_approximated"]

ap = argparse.ArgumentParser()
ap.add_argument("--dir", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
src = Path(a.dir)

rows_out = []
for tp in sorted((src / "truth").glob("abc_*.truth.json")):
    tag = tp.name[: -len(".truth.json")]
    rec = json.loads(tp.read_text())
    out = {k: rec.get(k) for k in COLS if k in rec}
    out.update(tag=tag, draw=tag.split("_n")[0], scenario="n%d" % rec["n"],
               demes=len(rec.get("deme_sizes", [])) or 1,
               rho_per_site=rec.get("rho"))
    log_p = src / tag / f"{tag}.3s.log"
    log = log_p.read_text() if log_p.exists() else ""
    rec_csv = src / tag / f"{tag}.3s.rec.csv"
    if "Log saved" not in log:
        out.update(status="missing", pvals_approximated=-1)
        rows_out.append(out); continue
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
    rows_out.append(out)

with open(a.out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=COLS, extrasaction="ignore")
    w.writeheader(); w.writerows(rows_out)

st = defaultdict(int)
for r in rows_out:
    key = r["status"] if r["status"] != "ok" or r["pvals_approximated"] == 0 else "ok_but_approx_p"
    st[(r["scenario"], key)] += 1
for k in sorted(st): print(k, st[k])
print("wrote", a.out, len(rows_out), "rows")
