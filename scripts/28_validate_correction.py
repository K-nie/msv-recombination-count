#!/usr/bin/env python3
"""
End-to-end validation of the derived detection correction on fresh
known-truth screens.

    python3 scripts/28_validate_correction.py --out results/tables/validation.csv \
        --threeseq /path/to/3seq --sizes 100,300 --rhos 5e-07,2e-06,8e-06 --reps 4

Why this run exists. `scripts/22_sim_recomb_truth.py` kept only the summary
counts of each simulated screen, not the per-child 3SEQ output, so the
multiplicity of each detected signature -- how many children carry it -- was
lost. The correction derived in `scripts/27_detection_correction.py` is a
statement about exactly that distribution, so validating it needs screens
whose per-child output is kept alongside the known truth. The simulation
itself is imported from `scripts/22_sim_recomb_truth.py` unchanged, so the
genealogies, mutation model and parameters are the ones already calibrated
against the real alignment.

Output is one row per replicate: the true number of topology-changing
recombinations, the number of children flagged, the detected counts under
each criterion, and the full multiplicity vector of the exact-signature and
binned-signature classes.
"""

import argparse
import csv
import importlib.util
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path


def load_sim_module(path):
    spec = importlib.util.spec_from_file_location("sim22", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim-module", default="scripts/22_sim_recomb_truth.py")
    ap.add_argument("--threeseq", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--sizes", default="100,300")
    ap.add_argument("--rhos", default="5e-07,2e-06,8e-06")
    ap.add_argument("--reps", type=int, default=4)
    ap.add_argument("--seq-len", type=int, default=2778)
    ap.add_argument("--mu", type=float, default=3.6e-05)
    ap.add_argument("--Ne", type=float, default=1000.0)
    ap.add_argument("--tolerance", type=int, default=50)
    ap.add_argument("--seed", type=int, default=20261207)
    ap.add_argument("--ptable", default=None, help="3SEQ p-value table")
    ap.add_argument("--workdir", default=None)
    a = ap.parse_args()

    sim = load_sim_module(a.sim_module)
    sizes = [int(x) for x in a.sizes.split(",")]
    rhos = [float(x) for x in a.rhos.split(",")]
    work = Path(a.workdir or tempfile.mkdtemp(prefix="valrec_"))
    work.mkdir(parents=True, exist_ok=True)
    print("work dir:", work, flush=True)

    rows = []
    for n in sizes:
        for rho in rhos:
            for rep in range(a.reps):
                seed = a.seed + 1000 * sizes.index(n) + 100 * rhos.index(rho) + rep
                tag = "v_n%d_r%g_%d" % (n, rho, rep)
                mts, true_re, true_topo = sim.simulate(
                    n, a.seq_len, rho, a.mu, a.Ne, seed)
                fasta = work / (tag + ".fasta")
                poly = sim.write_fasta(mts, str(fasta), seed)
                out = subprocess.run(
                    "yes Y | %s -full %s %s -id %s"
                    % (a.threeseq, fasta.name,
                       ("-ptable " + a.ptable) if a.ptable else "", tag),
                    shell=True, cwd=work, capture_output=True, text=True)
                rec = work / (tag + ".3s.rec.csv")
                delim = ","
                if not rec.exists():
                    rec = work / (tag + ".3s.rec")      # 3SEQ build 170612
                    delim = "\t"
                if not rec.exists():
                    print("  %s: no output (%s)" % (tag, out.stdout[-200:]),
                          flush=True)
                    rows.append({"n": n, "rho_per_site": rho, "replicate": rep,
                                 "true_re_events": true_re,
                                 "true_topology_changes": true_topo,
                                 "polymorphic_columns": poly, "m": 0,
                                 "detected_bp_bin": 0, "detected_bp_exact": 0,
                                 "approximated": 0,
                                 "mult_exact": "", "mult_bin": "",
                                 "status": "no_recombinant_triplets"})
                    continue
                recs = list(csv.DictReader(open(rec), delimiter=delim))
                exact, binned = Counter(), Counter()
                used = 0
                approx = 0
                for r in recs:
                    bp = sim.parse_bp(r["breakpoints"])
                    if bp is None:
                        continue
                    used += 1
                    approx += 1 if r.get("HS?", "0").strip() not in ("0", "") else 0
                    exact[r["breakpoints"].split(",")[0].strip()] += 1
                    binned[tuple(int(x // a.tolerance) for x in bp)] += 1
                rows.append({
                    "n": n, "rho_per_site": rho, "replicate": rep,
                    "true_re_events": true_re, "true_topology_changes": true_topo,
                    "polymorphic_columns": poly, "m": used,
                    "detected_bp_bin": len(binned),
                    "detected_bp_exact": len(exact),
                    "approximated": approx,
                    "mult_exact": ";".join(str(v) for v in sorted(exact.values(), reverse=True)),
                    "mult_bin": ";".join(str(v) for v in sorted(binned.values(), reverse=True)),
                    "status": "ok"})
                print("  %s: true_topo=%d m=%d bin=%d exact=%d approx=%d"
                      % (tag, true_topo, used, len(binned), len(exact), approx),
                      flush=True)
                for p in work.glob(tag + "*"):
                    if p.suffix in (".fasta",) or p.name.endswith(".3s.log"):
                        p.unlink()

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
