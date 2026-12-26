#!/usr/bin/env python3
"""
Coalescent simulation with recombination, where the true number of events is
known, run through the same 3SEQ screen and event-grouping as the real data.

    ~/miniconda3/envs/slim_env/bin/python scripts/22_sim_recomb_truth.py \
        --out-prefix results/tables/recomb_sim --replicates 10

Why this exists. The saturation seen in notes/16 and in the subsampling curve
could be a property of the virus (few distinguishable exchanges exist) or a
property of the instrument (3SEQ plus any event-grouping rule cannot resolve
more than a bounded number of events however many sequences it is given).
Real data cannot separate the two because the true event count is unknown.
A simulation can: msprime records the ancestral recombination graph, so the
true count is an output of the simulation rather than an estimate.

Three counts are reported per simulation, and they are not interchangeable:

  true_re_events        recombination events in the full ARG, i.e. every
                        crossover that occurred in the ancestry of the sample
  true_topology_changes breakpoints at which the local tree topology actually
                        differs from its left neighbour. A crossover between
                        two lineages that are already sisters leaves no trace
                        in the sequences, so this is the ceiling on what ANY
                        detection method could recover, not just 3SEQ
  detected_*            distinct events after collapsing 3SEQ triplets

The relevant comparison for the saturation claim is detected against
true_topology_changes. Comparing against true_re_events understates any
method, which is why both are written out.

Grouping criteria. notes/16's coarsest criterion groups by parental STRAIN
label. Simulated sequences have no strain labels and inventing them would
make the comparison circular, so the simulation validates only the
breakpoint-based criteria, plus a parent-sequence-pair criterion that is
strictly finer than the strain-pair one. This is a real limitation of the
benchmark and is stated in notes/19 rather than papered over.

Mutation rate is calibrated so that the simulated alignments carry a similar
proportion of polymorphic columns to the real 933-genome alignment; the
calibration is reported in the manifest written alongside the results.

Requires msprime and tskit (conda env slim_env) and the 3SEQ binary used for
the real screen.
"""

import argparse
import csv
import json
import random
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from collections import Counter
from pathlib import Path

import msprime
import numpy as np
import tskit

BASES = "ACGT"


def island_demography(demes, Ne, migration_rate):
    """
    Symmetric island model. The real panel is strongly structured -- eleven
    named strains, mean pairwise divergence 0.066 against a median of 0.031 --
    whereas a panmictic coalescent gives a much tighter divergence
    distribution. Running the benchmark under both a panmictic and a
    structured history shows whether the detection behaviour depends on that
    structure rather than assuming it does not.
    """
    dem = msprime.Demography.isolated_model([Ne] * demes)
    dem.set_symmetric_migration_rate(
        [f"pop_{i}" for i in range(demes)], migration_rate)
    return dem


def unbalanced_sizes(n, weights):
    """
    Split n samples across demes in proportion to `weights`, giving every deme
    at least one sample. The real panel is extremely unbalanced -- 760 of 933
    genomes are MSV-A and five strains have five genomes or fewer -- and that
    imbalance is why the real divergence distribution has a mean well above
    its median. A symmetric island model with equal sampling does not
    reproduce that shape, so the structured variant of the benchmark mirrors
    the observed strain sizes instead.
    """
    total = sum(weights)
    raw = [max(1, int(round(n * w / total))) for w in weights]
    # fix rounding against the largest deme, which absorbs the slack
    while sum(raw) > n:
        raw[raw.index(max(raw))] -= 1
    while sum(raw) < n:
        raw[raw.index(max(raw))] += 1
    return raw


def simulate(n, seq_len, rho_per_site, mu_per_site, Ne, seed,
             demes=1, migration_rate=0.0, deme_weights=None):
    """
    One coalescent simulation with recombination and nucleotide mutations.

    ploidy=1 because MSV is a haploid single-stranded DNA genome; with
    ploidy=1 msprime's time scale is in units of Ne generations and the
    pairwise coalescent rate is 1/Ne.
    """
    if demes > 1:
        dem = island_demography(demes, Ne, migration_rate)
        if deme_weights:
            per = unbalanced_sizes(n, deme_weights[:demes])
        else:
            per = [n // demes] * demes
            for i in range(n - sum(per)):
                per[i] += 1
        samples = {f"pop_{i}": per[i] for i in range(demes)}
        ts = msprime.sim_ancestry(
            samples=samples, ploidy=1, sequence_length=seq_len,
            recombination_rate=rho_per_site, demography=dem,
            record_full_arg=True, random_seed=seed,
        )
    else:
        ts = msprime.sim_ancestry(
            samples=n,
            ploidy=1,
            sequence_length=seq_len,
            recombination_rate=rho_per_site,
            population_size=Ne,
            record_full_arg=True,
            random_seed=seed,
        )
    # Full-ARG recombination nodes come in pairs, one per child edge.
    re_nodes = int(np.sum(
        (ts.tables.nodes.flags & msprime.NODE_IS_RE_EVENT) != 0))
    true_re_events = re_nodes // 2

    # Trees that differ topologically from their left neighbour. simplify()
    # first so the comparison is over the genealogy of the sample only.
    # Topology is compared by clade set (the set of sample sets subtended by
    # each internal node), not by Tree.rank(), whose ranking space is only
    # enumerable for very small trees.
    simple = ts.simplify(keep_unary=False)
    changes = 0
    prev = None
    for tree in simple.trees():
        clades = frozenset(
            frozenset(tree.samples(u)) for u in tree.nodes()
            if tree.num_children(u) > 0
        )
        if prev is not None and clades != prev:
            changes += 1
        prev = clades
    true_topology_changes = changes

    mts = msprime.sim_mutations(
        simple, rate=mu_per_site, model=msprime.JC69(), random_seed=seed + 1
    )
    return mts, true_re_events, true_topology_changes


def write_fasta(mts, path, seed):
    """FASTA for 3SEQ. Invariant sites get a random but fixed reference base."""
    rng = random.Random(seed)
    ref = "".join(rng.choice(BASES) for _ in range(int(mts.sequence_length)))
    with open(path, "w") as fh:
        for i, aln in enumerate(mts.alignments(reference_sequence=ref)):
            fh.write(f">sim{i:04d}\n{aln}\n")
    # polymorphic-column count, for the diversity calibration record
    cols = np.array([list(a) for a in mts.alignments(reference_sequence=ref)])
    poly = int(np.sum([len(set(cols[:, j])) > 1 for j in range(cols.shape[1])]))
    return poly


def run_3seq(fasta, workdir, binary, tag):
    """3SEQ -full; `yes Y` answers the p-value table memory prompt."""
    cmd = f"yes Y | {binary} -full {fasta} -id {tag}"
    res = subprocess.run(cmd, shell=True, cwd=workdir,
                         capture_output=True, text=True)
    rec = Path(workdir) / f"{tag}.3s.rec.csv"
    log = Path(workdir) / f"{tag}.3s.log"
    if not rec.exists():
        return None, res.stdout + res.stderr, log.read_text() if log.exists() else ""
    rows = list(csv.DictReader(open(rec)))
    return rows, res.stdout, log.read_text() if log.exists() else ""


BP_RE = re.compile(r"^(\d+)-(\d+)$")


def parse_bp(cell):
    cell = cell.split(",")[0].strip()
    mids = []
    for part in cell.split("&"):
        m = BP_RE.match(part.strip())
        if not m:
            return None
        mids.append((int(m.group(1)) + int(m.group(2))) / 2.0)
    return tuple(mids) if len(mids) == 2 else None


def group(rows, tolerance):
    """
    Detected event counts. Criteria are the breakpoint-based ones from
    scripts/17_recomb_events.py with the strain label replaced by the parent
    sequence identity, which is the finest available analogue.
    """
    sig_exact, bp_bin, parentpair_bp, parentpair = set(), set(), set(), set()
    used = 0
    for r in rows:
        bp = parse_bp(r["breakpoints"])
        if bp is None:
            continue
        used += 1
        binned = tuple(int(x // tolerance) for x in bp)
        pair = tuple(sorted((r["P_ACCNUM"], r["Q_ACCNUM"])))
        sig_exact.add(r["breakpoints"].split(",")[0].strip())
        bp_bin.add(binned)
        parentpair.add(pair)
        parentpair_bp.add((pair, binned))
    return {
        "triplets": len(rows),
        "triplets_used": used,
        "detected_bp_exact": len(sig_exact),
        "detected_bp_bin": len(bp_bin),
        "detected_parentpair": len(parentpair),
        "detected_parentpair_bp": len(parentpair_bp),
    }



def truth_record(job):
    """
    The simulation half of a replicate: everything that is known before 3SEQ
    is run. Split out so the simulation can happen here and the screen on a
    cluster, without the two halves drifting apart: the same function builds
    these fields whichever mode the script runs in.
    """
    (tag, n, rho, args_d, seed) = job
    mts, true_re, true_topo = simulate(
        n, args_d["seq_len"], rho, args_d["mu"], args_d["Ne"], seed,
        demes=args_d["demes"], migration_rate=args_d["migration_rate"],
        deme_weights=args_d["deme_weights"])
    return mts, {
        "n": n, "rho_per_site": rho, "mu_per_site": args_d["mu"],
        "Ne": args_d["Ne"], "demes": args_d["demes"],
        "migration_rate": args_d["migration_rate"] if args_d["demes"] > 1 else 0.0,
        "replicate": int(tag.rsplit("_", 1)[1]), "seed": seed,
        "mean_pairwise_divergence": round(
            float(mts.diversity(span_normalise=True)), 5),
        "segregating_sites": mts.num_sites,
        "true_re_events": true_re,
        "true_topology_changes": true_topo,
    }


def emit_one(job):
    """Write one replicate's alignment and its truth record, run no screen."""
    (tag, n, rho, args_d, seed) = job
    outdir = Path(args_d["emit_dir"])
    truth_path = outdir / f"{tag}.truth.json"
    fasta = outdir / f"{tag}.fasta"
    if truth_path.exists() and fasta.exists():
        return json.loads(truth_path.read_text())
    mts, rec = truth_record(job)
    rec["polymorphic_columns"] = write_fasta(mts, fasta, seed)
    truth_path.write_text(json.dumps(rec))
    return rec


def ingest_one(tag, args_d):
    """
    Fold one externally produced 3SEQ run back in. The screen may have run
    anywhere; the collapsing is done here, by the same `group()` the local
    path uses, so a cluster result and a laptop result are the same function
    of the same rec.csv rather than two implementations that agree by luck.
    """
    src = Path(args_d["ingest_dir"])
    rec = json.loads((src / f"{tag}.truth.json").read_text())
    run = src / tag
    rec_csv = run / f"{tag}.3s.rec.csv"
    log_path = run / f"{tag}.3s.log"
    log = log_path.read_text() if log_path.exists() else ""
    if not rec_csv.exists():
        rec.update({"triplets": 0, "triplets_used": 0,
                    "detected_bp_exact": 0, "detected_bp_bin": 0,
                    "detected_parentpair": 0, "detected_parentpair_bp": 0,
                    "status": "no_recombinant_triplets" if log
                              else "missing"})
    else:
        rec.update(group(list(csv.DictReader(open(rec_csv))),
                         args_d["tolerance"]))
        rec["status"] = "ok"
    m = re.search(r"p-values approximated \(HS\) :\s+(\d+)", log)
    rec["pvals_approximated"] = int(m.group(1)) if m else -1
    return rec


def one_replicate(job):
    """
    One simulation plus one 3SEQ screen, run in a worker process. Resumable:
    a replicate whose result JSON exists is returned from disk untouched.
    """
    (tag, n, rho, args_d, seed) = job
    tmp = Path(args_d["workdir"])
    result_path = tmp / f"{tag}.result.json"
    if result_path.exists():
        return json.loads(result_path.read_text())

    mts, true_re, true_topo = simulate(
        n, args_d["seq_len"], rho, args_d["mu"], args_d["Ne"], seed,
        demes=args_d["demes"], migration_rate=args_d["migration_rate"],
        deme_weights=args_d["deme_weights"])
    fasta = tmp / f"{tag}.fasta"
    poly = write_fasta(mts, fasta, seed)
    rows, _stdout, log = run_3seq(fasta.name, str(tmp), args_d["binary"], tag)

    rec = {
        "n": n, "rho_per_site": rho, "mu_per_site": args_d["mu"],
        "Ne": args_d["Ne"], "demes": args_d["demes"],
        "migration_rate": args_d["migration_rate"] if args_d["demes"] > 1 else 0.0,
        "replicate": int(tag.rsplit("_", 1)[1]), "seed": seed,
        "mean_pairwise_divergence": round(
            float(mts.diversity(span_normalise=True)), 5),
        "segregating_sites": mts.num_sites,
        "polymorphic_columns": poly,
        "true_re_events": true_re,
        "true_topology_changes": true_topo,
    }
    if rows is None:
        rec.update({"triplets": 0, "triplets_used": 0,
                    "detected_bp_exact": 0, "detected_bp_bin": 0,
                    "detected_parentpair": 0, "detected_parentpair_bp": 0,
                    "status": "no_recombinant_triplets"})
    else:
        rec.update(group(rows, args_d["tolerance"]))
        rec["status"] = "ok"
    m = re.search(r"p-values approximated \(HS\) :\s+(\d+)", log)
    rec["pvals_approximated"] = int(m.group(1)) if m else -1
    # keep only the small files; the alignments are reproducible from the seed
    try:
        fasta.unlink()
    except OSError:
        pass
    result_path.write_text(json.dumps(rec))
    return rec


def _finish(records, out, args, sizes, rhos, weights):
    if args.append:
        old_path = Path(f"{out}_truth.csv")
        if old_path.exists():
            key = lambda r: (int(float(r["demes"])), int(float(r["n"])),
                             float(r["rho_per_site"]), int(float(r["replicate"])))
            fresh = {key(r) for r in records}
            kept = [r for r in csv.DictReader(open(old_path))
                    if key(r) not in fresh]
            for r in kept:
                for k, v in list(r.items()):
                    if k in ("n", "replicate", "demes", "segregating_sites",
                             "true_re_events", "true_topology_changes",
                             "triplets", "triplets_used", "detected_bp_exact",
                             "detected_bp_bin", "detected_parentpair",
                             "detected_parentpair_bp", "pvals_approximated"):
                        r[k] = int(float(v))
                    elif k != "status":
                        r[k] = float(v)
            print(f"keeping {len(kept)} existing rows, adding {len(records)}")
            records = kept + records
    records.sort(key=lambda r: (r["rho_per_site"], r["n"], r["replicate"]))
    with open(f"{out}_truth.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(records[0].keys()))
        w.writeheader()
        w.writerows(records)

    manifest = {
        "msprime": msprime.__version__,
        "tskit": tskit.__version__,
        "python": sys.version.split()[0],
        "threeseq": args.binary,
        # taken from the records rather than from the arguments, so an
        # --append run describes the whole table and not just its last tier
        "sizes": sorted({int(r["n"]) for r in records}),
        "rho": sorted({float(r["rho_per_site"]) for r in records}),
        "mu": args.mu, "Ne": args.Ne,
        "demes": args.demes, "migration_rate": args.migration_rate,
        "deme_weights": weights,
        "mean_pairwise_divergence_real_alignment": 0.0664,
        "mean_pairwise_divergence_simulated_median": float(
            np.median([r["mean_pairwise_divergence"] for r in records])),
        "seq_len": args.seq_len, "replicates": args.replicates,
        "replicates_per_cell": {
            str(k): v for k, v in sorted(Counter(
                (int(r["n"]), float(r["rho_per_site"])) for r in records
            ).items())
        },
        "tolerance_nt": args.tolerance, "seed": args.seed,
        "polymorphic_columns_real_alignment": 1806,
        "polymorphic_columns_simulated_median": float(
            np.median([r["polymorphic_columns"] for r in records])),
        "approximated_pvalues_any": any(r["pvals_approximated"] > 0
                                        for r in records),
    }
    with open(f"{out}_manifest.json", "w") as fh:
        json.dump(manifest, fh, indent=2)

    n_approx = sum(1 for r in records if r["pvals_approximated"] > 0)
    if n_approx:
        print(f"\nWARNING: {n_approx} of {len(records)} replicates needed "
              f"Hogan-Siegmund approximated p-values. The 700^3 table was too "
              f"small for their polymorphic-site counts, so those detections "
              f"are not exact and are not comparable with the real screen, "
              f"which had none. Lower --mu or exclude them.")
    print(f"\nwrote {out}_truth.csv and {out}_manifest.json")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-prefix", default="results/tables/recomb_sim")
    ap.add_argument("--binary",
                    default=str(Path.home() / "miniconda3/envs/geneconv3seq/bin/3seq"))
    ap.add_argument("--sizes", default="50,100,200,300")
    ap.add_argument("--rho", default="1e-7,1e-6,5e-6,2e-5",
                    help="recombination rate per site per generation")
    ap.add_argument("--mu", type=float, default=3.6e-5,
                    help="mutation rate per site per generation; the default "
                         "is calibrated on observed p-distance, not on "
                         "tskit's diversity statistic, and gives mean "
                         "pairwise divergence 0.062 against the real "
                         "alignment's 0.0664")
    ap.add_argument("--demes", type=int, default=1,
                    help="1 = panmictic; >1 = symmetric island model. See "
                         "notes/19 on why the headline benchmark is panmictic")
    ap.add_argument("--migration-rate", type=float, default=5e-4,
                    help="symmetric migration rate when --demes > 1")
    ap.add_argument("--deme-weights", default=None,
                    help="comma-separated sampling weights across demes, e.g. "
                         "the observed strain sizes "
                         "760,66,38,36,12,7,5,4,2,2,1")
    ap.add_argument("--Ne", type=float, default=1000.0)
    ap.add_argument("--seq-len", type=int, default=2778,
                    help="columns in the real alignment")
    ap.add_argument("--replicates", type=int, default=10)
    ap.add_argument("--tolerance", type=int, default=50)
    ap.add_argument("--seed", type=int, default=20261205)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--workdir", default=None)
    ap.add_argument("--emit-only", default=None, metavar="DIR",
                    help="simulate every planned replicate, write its FASTA "
                         "and its truth record into DIR, and stop without "
                         "running a screen. This is how an n = 933 tier is "
                         "shipped to a cluster: the simulation is seconds, "
                         "the screen is hours")
    ap.add_argument("--ingest", default=None, metavar="DIR",
                    help="collapse 3SEQ runs produced elsewhere. DIR holds "
                         "the <tag>.truth.json files written by --emit-only "
                         "and one <tag>/ directory per completed screen")
    ap.add_argument("--append", action="store_true",
                    help="merge into an existing <out-prefix>_truth.csv "
                         "rather than replacing it; rows are keyed on "
                         "(demes, n, rho, replicate) and the new ones win")
    args = ap.parse_args()

    sizes = [int(s) for s in args.sizes.split(",")]
    rhos = [float(x) for x in args.rho.split(",")]
    out = Path(args.out_prefix)
    out.parent.mkdir(parents=True, exist_ok=True)

    weights = ([float(x) for x in args.deme_weights.split(",")]
               if args.deme_weights else None)
    tmp = args.workdir or tempfile.mkdtemp(prefix="simrec_")
    Path(tmp).mkdir(parents=True, exist_ok=True)
    print(f"work dir: {tmp}")

    args_d = {"workdir": str(tmp), "seq_len": args.seq_len, "mu": args.mu,
              "emit_dir": args.emit_only, "ingest_dir": args.ingest,
              "Ne": args.Ne, "demes": args.demes,
              "migration_rate": args.migration_rate,
              "deme_weights": weights, "binary": args.binary,
              "tolerance": args.tolerance}

    jobs = []
    seed = args.seed
    for rho in rhos:
        for n in sizes:
            for rep in range(args.replicates):
                seed += 7
                tag = f"s_d{args.demes}_n{n}_r{rho:g}_{rep}"
                jobs.append((tag, n, rho, args_d, seed))
    print(f"{len(jobs)} simulations to run, {args.jobs} at a time")

    if args.emit_only:
        outdir = Path(args.emit_only)
        outdir.mkdir(parents=True, exist_ok=True)
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            futs = {pool.submit(emit_one, j): j[0] for j in jobs}
            for i, fut in enumerate(as_completed(futs), 1):
                r = fut.result()
                print(f"[{i}/{len(jobs)}] n={r['n']} rho={r['rho_per_site']:g} "
                      f"poly={r['polymorphic_columns']} "
                      f"true_topo={r['true_topology_changes']}", flush=True)
        with open(outdir / "tags.txt", "w") as fh:
            for j in jobs:
                fh.write(j[0] + "\n")
        print(f"\nwrote {len(jobs)} alignments and truth records to {outdir}")
        return

    records = []
    if args.ingest:
        for j in jobs:
            records.append(ingest_one(j[0], args_d))
            r = records[-1]
            print(f"n={r['n']} rho={r['rho_per_site']:g} "
                  f"true_topo={r['true_topology_changes']} "
                  f"detected={r.get('detected_bp_bin')} "
                  f"approx_p={r['pvals_approximated']} {r['status']}")
        bad = [r for r in records if r["status"] == "missing"]
        if bad:
            print(f"\nWARNING: {len(bad)} replicates have no 3SEQ output and "
                  f"are written with status=missing; they are NOT zeros and "
                  f"must be excluded, not averaged in")
        _finish(records, out, args, sizes, rhos, weights)
        return

    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futs = {pool.submit(one_replicate, j): j[0] for j in jobs}
        done = 0
        for fut in as_completed(futs):
            rec = fut.result()
            records.append(rec)
            done += 1
            print(f"[{done}/{len(jobs)}] n={rec['n']} rho={rec['rho_per_site']:g} "
                  f"poly={rec['polymorphic_columns']} "
                  f"true_re={rec['true_re_events']} "
                  f"true_topo={rec['true_topology_changes']} "
                  f"detected={rec['detected_bp_bin']} "
                  f"approx_p={rec['pvals_approximated']} {rec['status']}",
                  flush=True)

    _finish(records, out, args, sizes, rhos, weights)


if __name__ == "__main__":
    main()
