#!/usr/bin/env python3
"""
Rerun the 3SEQ screen on random subsamples of the alignment and count distinct
recombination events at each sample size, with detection and parent
attribution re-done at every size.

    python3 scripts/21_subsample_screen.py \
        --alignment data/processed/msv_935.aln.fasta \
        --sizes 50,100,150,200 --replicates 20 --jobs 10 \
        --workdir /path/to/scratch --out results/tables/recomb_subsample_screen.csv

This is the curve the saturation claim in notes/16 needs. Subsampling the rows
of the saved 933-genome output cannot answer it: 3SEQ reports the best
triplet per child given the sequences available as parents, so removing
sequences changes which triplet wins, and notes/16 shows that attribution
does move (three of the ten strain pairs found in the 96-genome subset are
absent at full scale). Re-detection is the only faithful rarefaction, so each
replicate here is a real 3SEQ run on a real subsample.

What is held identical to the full-scale run
  - the same 3SEQ binary and the same pre-computed p-value table
  - `-full`, every sequence serving as both parent and child
  - the collapsing criteria, imported from scripts/17_recomb_events.py

What necessarily differs with n
  - 3SEQ's multiple-comparison threshold, which is 0.05 / (n(n-1)(n-2)) and
    so becomes less stringent as n falls. That is the correct threshold for a
    screen of n sequences, and it works against the saturation claim rather
    than for it: a smaller screen is tested at a looser threshold, so any
    saturation observed is not an artefact of correction.

Each replicate's log is parsed and its threshold, parent and child counts and
count of approximated p-values are written out, so the runs can be checked
rather than assumed.

Runs are resumable: a replicate whose result JSON already exists is skipped.
"""

import argparse
import csv
import importlib.util
import json
import random
import re
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent


def load_events_module():
    spec = importlib.util.spec_from_file_location(
        "recomb_events", SCRIPTS / "17_recomb_events.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


EV = load_events_module()


def read_fasta(path):
    seqs, name, buf = [], None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs.append((name, "".join(buf)))
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs.append((name, "".join(buf)))
    return seqs


LOG_PATTERNS = {
    "threshold": r"Need a p-value of ([0-9.eE+-]+) to survive",
    "n_parents": r"Using (\d+) sequences as parents",
    "n_children": r"Using (\d+) sequences as children",
    "triples_tested": r"Number of triples tested :\s+([0-9.eE+-]+)",
    "pvals_approximated": r"p-values approximated \(HS\) :\s+(\d+)",
    "recombinant_triplets": r"Number of recombinant triplets :\s+(\d+)",
    "recombinant_sequences": r"Number of distinct recombinant sequences :\s+(\d+)",
}


def parse_log(text):
    out = {}
    for key, pat in LOG_PATTERNS.items():
        m = re.search(pat, text)
        out[key] = float(m.group(1)) if m else None
    return out


def group_counts(rows, tolerance):
    """Distinct events under the three criteria of notes/16."""
    strain_pair, strain_pair_bp, sig_exact = set(), set(), set()
    used = 0
    for r in rows:
        bp = EV.parse_breakpoints(r["breakpoints"])
        if bp is None:
            continue
        used += 1
        pair = tuple(sorted((EV.strain_of(r["P_ACCNUM"]),
                             EV.strain_of(r["Q_ACCNUM"]))))
        strain_pair.add(pair)
        strain_pair_bp.add((pair, tuple(int(x // tolerance) for x in bp)))
        sig_exact.add((pair, r["breakpoints"].split(",")[0].strip()))
    return {
        "triplets": len(rows),
        "triplets_used": used,
        "strain_pair": len(strain_pair),
        "strain_pair_bp": len(strain_pair_bp),
        "signature_exact": len(sig_exact),
        "strain_pairs_listed": ";".join(
            sorted("|".join(p) for p in strain_pair)),
    }


def one_replicate(job):
    """Run one subsample through 3SEQ and collapse it. Executed in a worker."""
    (tag, members, workdir, binary, tolerance, alignment_index) = job
    workdir = Path(workdir)
    result_path = workdir / f"{tag}.result.json"
    if result_path.exists():
        return json.loads(result_path.read_text())

    run_dir = workdir / tag
    run_dir.mkdir(parents=True, exist_ok=True)
    fasta = run_dir / f"{tag}.fasta"
    with open(fasta, "w") as fh:
        for name in members:
            fh.write(f">{name}\n{alignment_index[name]}\n")

    cmd = f"yes Y | {binary} -full {fasta.name} -id {tag}"
    proc = subprocess.run(cmd, shell=True, cwd=run_dir,
                          capture_output=True, text=True)
    log_path = run_dir / f"{tag}.3s.log"
    log_text = log_path.read_text() if log_path.exists() else proc.stdout
    rec_path = run_dir / f"{tag}.3s.rec.csv"

    rec = {"tag": tag, "n": len(members), "returncode": proc.returncode}
    rec.update(parse_log(log_text))
    if rec_path.exists():
        rows = list(csv.DictReader(open(rec_path)))
        rec.update(group_counts(rows, tolerance))
        rec["status"] = "ok"
    else:
        rec.update({"triplets": 0, "triplets_used": 0, "strain_pair": 0,
                    "strain_pair_bp": 0, "signature_exact": 0,
                    "strain_pairs_listed": "", "status": "no_rec_file"})
    result_path.write_text(json.dumps(rec))
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alignment", default="data/processed/msv_935.aln.fasta")
    ap.add_argument("--sizes", default="50,100,150,200,300,500,700")
    ap.add_argument("--replicates", type=int, default=20)
    ap.add_argument("--rep-plan", default=None,
                    help="per-size replicate counts, e.g. 50:20,500:10,700:6; "
                         "sizes not listed use --replicates")
    ap.add_argument("--jobs", type=int, default=10)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--out", default="results/tables/recomb_subsample_screen.csv")
    ap.add_argument("--binary",
                    default=str(Path.home() / "miniconda3/envs/geneconv3seq/bin/3seq"))
    ap.add_argument("--tolerance", type=int, default=50)
    ap.add_argument("--seed", type=int, default=20261205)
    ap.add_argument("--fixed-set", default=None,
                    help="CSV of sequence ids to run as one extra labelled "
                         "replicate, e.g. the farthest-point set of notes/02")
    ap.add_argument("--fixed-set-column", default=None)
    ap.add_argument("--fixed-set-tag", default="fixed")
    ap.add_argument("--emit-only", default=None,
                    help="write each planned replicate's FASTA to this "
                         "directory and exit, running no screen. Used to ship "
                         "subsets to a cluster: the subsets are drawn by the "
                         "same seeded sampler as a local run, so a replicate "
                         "computed remotely is the same replicate")
    ap.add_argument("--ingest", default=None,
                    help="directory of finished run folders produced "
                         "elsewhere, each named for its tag and holding that "
                         "tag's .3s.rec.csv and .3s.log. They are collapsed "
                         "with the same criteria as local runs and written "
                         "into --workdir as result JSONs. No screen is run")
    args = ap.parse_args()

    seqs = read_fasta(args.alignment)
    index = {n: s for n, s in seqs}
    names = [n for n, _ in seqs]
    print(f"alignment: {len(names)} sequences, {len(seqs[0][1])} columns")

    rep_plan = {}
    if args.rep_plan:
        for item in args.rep_plan.split(","):
            k, v = item.split(":")
            rep_plan[int(k)] = int(v)

    workdir = Path(args.workdir)
    workdir.mkdir(parents=True, exist_ok=True)

    jobs = []
    for size in [int(s) for s in args.sizes.split(",")]:
        if size > len(names):
            print(f"skipping size {size}: larger than the alignment")
            continue
        reps = rep_plan.get(size, args.replicates)
        for rep in range(reps):
            rng = random.Random(args.seed * 1_000_003 + size * 1009 + rep)
            members = rng.sample(names, size)
            jobs.append((f"n{size}_r{rep:03d}", members, str(workdir),
                         args.binary, args.tolerance, index))

    if args.fixed_set:
        with open(args.fixed_set) as fh:
            reader = csv.reader(fh)
            header = next(reader)
            col = 0
            if args.fixed_set_column:
                col = header.index(args.fixed_set_column)
            wanted = [r[col].strip() for r in reader if r and r[col].strip()]
        members = [n for n in names
                   if n in set(wanted) or n.split("_")[0] in set(wanted)]
        missing = len(wanted) - len(members)
        print(f"fixed set: {len(members)} of {len(wanted)} ids matched "
              f"({missing} unmatched)")
        if members:
            jobs.append((f"{args.fixed_set_tag}_n{len(members)}", members,
                         str(workdir), args.binary, args.tolerance, index))

    if args.emit_only:
        dest = Path(args.emit_only)
        dest.mkdir(parents=True, exist_ok=True)
        for tag, members, *_ in jobs:
            with open(dest / f"{tag}.fasta", "w") as fh:
                for name in members:
                    fh.write(f">{name}\n{index[name]}\n")
        print(f"wrote {len(jobs)} FASTA files to {dest}; no screen was run")
        return

    if args.ingest:
        src = Path(args.ingest)
        ingested = []
        for tag, members, *_ in jobs:
            rec_path = src / tag / f"{tag}.3s.rec.csv"
            log_path = src / tag / f"{tag}.3s.log"
            if not rec_path.exists() or not log_path.exists():
                continue
            rec = {"tag": tag, "n": len(members), "returncode": 0,
                   "source": "ingested"}
            rec.update(parse_log(log_path.read_text()))
            rows = list(csv.DictReader(open(rec_path)))
            rec.update(group_counts(rows, args.tolerance))
            rec["status"] = "ok"
            (workdir / f"{tag}.result.json").write_text(json.dumps(rec))
            ingested.append(rec)
            print(f"ingested {tag}: n={rec['n']} triplets={rec['triplets']} "
                  f"events={rec['strain_pair']}/{rec['strain_pair_bp']}/"
                  f"{rec['signature_exact']}")
        print(f"ingested {len(ingested)} replicates into {workdir}")
        if not ingested:
            return

    print(f"{len(jobs)} replicates to run, {args.jobs} at a time")
    results = []
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futs = {pool.submit(one_replicate, j): j[0] for j in jobs}
        done = 0
        for fut in as_completed(futs):
            rec = fut.result()
            results.append(rec)
            done += 1
            print(f"[{done}/{len(jobs)}] {rec['tag']} n={rec['n']} "
                  f"triplets={rec['triplets']} "
                  f"events={rec['strain_pair']}/{rec['strain_pair_bp']}/"
                  f"{rec['signature_exact']} {rec['status']}", flush=True)

    if not results:
        sys.exit("no replicates ran")
    results.sort(key=lambda r: (r["n"], r["tag"]))
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fields = ["tag", "n", "status", "returncode", "threshold", "n_parents",
              "n_children", "triples_tested", "pvals_approximated",
              "recombinant_triplets", "recombinant_sequences", "triplets",
              "triplets_used", "strain_pair", "strain_pair_bp",
              "signature_exact", "strain_pairs_listed"]
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(results)
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
