#!/usr/bin/env python3
"""Parse the RDP5CL summary tables and set them beside the known truth and the
3SEQ screen.

Input
  cluster/rdp/raw/<tag>/<tag>.fasta.csv   RDP5CL summary table, one per run
  cluster/rdp/raw/<tag>.rdp.out           the job's stdout, for the run time and
                                          the program's own event count
  results/tables/reporting_ceiling_n933.csv   K and the 3SEQ counts per replicate

Output
  results/tables/rdp5_vs_3seq_n933.csv    one row per simulated replicate
  results/tables/rdp5_real_alignment.csv  the real 933-genome alignment
  results/tables/rdp5_vs_3seq_summary.csv mean recovery by recombination rate

The event count is taken from the summary table and checked against the count
RDP5CL printed to its own log. A disagreement is an error, not a warning: it
would mean the table and the program disagree about what was found.
"""
import csv, glob, os, re, sys, statistics as st

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW  = os.path.join(ROOT, "cluster", "rdp", "raw")
TAB  = os.path.join(ROOT, "results", "tables")

METHODS = ["RDP", "GENECONV", "Bootscan", "Maxchi", "Chimaera",
           "SiSscan", "PhylPro", "LARD", "3Seq"]


def parse_summary(path):
    """Events from one RDP5CL summary .csv.

    The file carries a multi-line key, then a two-row header, then one block per
    event: a lead row holding the coordinates and the per-method p-values, and
    continuation rows naming further sequences. Only the lead rows are counted.
    """
    text = open(path, errors="replace").read()
    if text.strip().lower() == "no recombination detected":
        # RDP5CL writes this one line in place of a table when it finds nothing.
        # The run still completed: its log reports 0 unique events and the .rdp5
        # project file is written. This is a zero, not a failure.
        return []
    rows = list(csv.reader(open(path, newline="")))
    hdr = next((i for i, r in enumerate(rows)
                if r and r[0].strip().startswith("Recombination Event Number")), None)
    if hdr is None:
        raise ValueError(f"{path}: no event header row")
    ncol = len(rows[hdr])
    mstart = next(i for i, c in enumerate(rows[hdr]) if c.strip() == "RDP")
    events = []
    for r in rows[hdr + 1:]:
        if len(r) < 9 or not r[0].strip().isdigit() or not r[2].strip():
            continue
        clean = lambda s: s.strip().rstrip("*$^~ ").lstrip("^~ ")
        try:
            begin, end = int(clean(r[2])), int(clean(r[3]))
        except ValueError:
            continue
        nmeth = sum(1 for j in range(mstart, min(ncol, len(r)))
                    if r[j].strip() and r[j].strip().upper() != "NS")
        raw_rec = r[8].strip()
        events.append(dict(event=int(r[0]), begin=begin, end=end,
                           recombinant=raw_rec.lstrip("^~ "),
                           # RDP marks with ^ an event whose recombinant may have
                           # been misidentified (a parent may be the recombinant)
                           flagged=raw_rec.startswith("^"),
                           n_methods=nmeth))
    return events


def choose_log(tag):
    """The log of the run that produced the output, among the logs for this tag.

    The seven densest replicates were run twice: once under a 30-minute limit,
    where RDP5CL was killed and wrote nothing, and again under two hours, where
    it finished. Both logs sit beside each other, and the stale one still reports
    its timeout and its last progress line. Taking the wrong one would attach a
    timeout and an incomplete event count to a complete result, so the log is
    chosen by whether the run it records actually finished.
    """
    cands = sorted(glob.glob(os.path.join(RAW, f"{tag}.rdp*.out")))
    done = [c for c in cands
            if "Summarized results" in open(c, errors="replace").read()
            or "Evidence of 0 unique" in open(c, errors="replace").read()]
    if len(done) > 1:
        done = [max(done, key=os.path.getmtime)]
    return (done[0] if done else None), cands


def parse_log(path):
    """Run time in seconds and the event count RDP5CL printed itself."""
    txt = open(path, errors="replace").read()
    counts = re.findall(r"Evidence of (\d+) unique recombination events detected", txt)
    t0 = re.search(r"rdp5cl_start=(\S+)", txt)
    t1 = re.search(r"rdp5cl_end=(\S+)", txt)
    code = re.search(r"rdp5cl_exit=(\d+)", txt)
    secs = None
    if t0 and t1:
        from datetime import datetime
        secs = (datetime.fromisoformat(t1.group(1))
                - datetime.fromisoformat(t0.group(1))).total_seconds()
    return dict(printed=int(counts[-1]) if counts else None,
                seconds=secs,
                exit=int(code.group(1)) if code else None)


def main():
    # K comes from each replicate's own truth record, which covers all 40.
    # The 3SEQ counts and the reporting ceiling come from the ceiling table, which
    # covers 38: the two it skips are the replicates where 3SEQ returned no
    # recombinant triplets at all, so their signature count is 0 rather than absent.
    import json
    truth = {}
    for f in glob.glob(os.path.join(ROOT, "results", "sim933_screens", "truth",
                                    "*.truth.json")):
        d = json.load(open(f))
        truth[(float(d["rho_per_site"]), int(d["replicate"]))] = dict(
            true_events=int(d["true_topology_changes"]),
            seed=d["seed"], seq3_signatures=0, ceiling_one_per_sequence=None,
            seq3_status="no_recombinant_triplets")
    with open(os.path.join(TAB, "reporting_ceiling_n933.csv")) as fh:
        for row in csv.DictReader(fh):
            k = (float(row["rho_per_site"]), int(row["replicate"]))
            if k not in truth:
                raise SystemExit(f"ceiling table row {k} has no truth record")
            if int(row["true_topology_changes_recorded"]) != truth[k]["true_events"]:
                raise SystemExit(f"{k}: ceiling table K "
                                 f"{row['true_topology_changes_recorded']} against "
                                 f"truth record {truth[k]['true_events']}")
            truth[k].update(seq3_signatures=int(row["detected_bp_exact"]),
                            ceiling_one_per_sequence=int(row["ceiling_one_per_sequence"]),
                            seq3_status="ok")

    sims, real, real_events, problems = [], None, [], []
    for d in sorted(glob.glob(os.path.join(RAW, "*", ""))):
        tag = os.path.basename(d.rstrip("/"))
        csvs = glob.glob(os.path.join(d, "*.fasta.csv"))
        if not csvs:
            problems.append(f"{tag}: no summary table")
            continue
        ev = parse_summary(csvs[0])
        log, all_logs = choose_log(tag)
        if log is None:
            raise SystemExit(f"{tag}: a summary table exists but no log records a "
                             f"completed run (logs seen: {all_logs})")
        lg = parse_log(log)
        if lg.get("printed") is None or lg["printed"] != len(ev):
            raise SystemExit(f"{tag}: summary table has {len(ev)} events, "
                             f"{os.path.basename(log)} reports {lg.get('printed')}")
        rec_log = os.path.basename(log)
        rec = dict(tag=tag,
                   rdp_events=len(ev),
                   # the published MSV analyses kept only events detected by two
                   # or more of the methods, so the same restriction is applied
                   # here for a like-for-like count
                   rdp_events_two_or_more_methods=sum(1 for e in ev if e["n_methods"] >= 2),
                   rdp_events_one_method=sum(1 for e in ev if e["n_methods"] == 1),
                   rdp_events_no_method=sum(1 for e in ev if e["n_methods"] == 0),
                   rdp_events_flagged_misidentified=sum(1 for e in ev if e["flagged"]),
                   rdp_events_wrapping_origin=sum(1 for e in ev if e["begin"] > e["end"]),
                   rdp_recombinant_sequences=len({e["recombinant"] for e in ev}),
                   rdp_methods_median=(st.median([e["n_methods"] for e in ev]) if ev else 0),
                   rdp_seconds=lg.get("seconds"),
                   rdp_exit=lg.get("exit"),
                   rdp_log=rec_log)
        m = re.match(r"s_d1_n(\d+)_r(\d+)em(\d+)_(\d+)$", tag) or \
            re.match(r"s_d1_n(\d+)_r([0-9.]+)e-(\d+)_(\d+)$", tag)
        if m:
            n, mant, expo, rep = m.group(1), m.group(2), m.group(3), m.group(4)
            rho = float(f"{mant}e-{expo}")
            t = truth.get((rho, int(rep)))
            if t is None:
                problems.append(f"{tag}: no truth record for rho={rho} replicate={rep}")
                continue
            rec.update(n=int(n), rho_per_site=rho, replicate=int(rep),
                       true_events=t["true_events"],
                       ceiling_one_per_sequence=t["ceiling_one_per_sequence"],
                       seq3_signatures=t["seq3_signatures"],
                       seq3_status=t["seq3_status"])
            rec["rdp_over_true"] = rec["rdp_events"] / rec["true_events"] if rec["true_events"] else None
            rec["seq3_over_true"] = rec["seq3_signatures"] / rec["true_events"] if rec["true_events"] else None
            rec["rdp_two_method_over_true"] = (rec["rdp_events_two_or_more_methods"] / rec["true_events"]
                                               if rec["true_events"] else None)
            sims.append(rec)
        else:
            real, real_events = rec, ev

    sims.sort(key=lambda r: (r["rho_per_site"], r["replicate"]))
    cols = ["tag", "n", "rho_per_site", "replicate", "true_events",
            "ceiling_one_per_sequence", "seq3_signatures", "seq3_status",
            "rdp_events", "rdp_events_two_or_more_methods",
            "rdp_events_one_method", "rdp_events_no_method",
            "rdp_recombinant_sequences", "rdp_events_wrapping_origin",
            "rdp_events_flagged_misidentified", "rdp_methods_median",
            "rdp_over_true", "rdp_two_method_over_true", "seq3_over_true",
            "rdp_seconds", "rdp_exit", "rdp_log"]
    out = os.path.join(TAB, "rdp5_vs_3seq_n933.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(sims)
    print(f"wrote {out}  ({len(sims)} replicates)")

    byrho = {}
    for r in sims:
        byrho.setdefault(r["rho_per_site"], []).append(r)
    srows = []
    for rho in sorted(byrho):
        g = byrho[rho]
        srows.append(dict(
            rho_per_site=rho, replicates=len(g),
            true_events_mean=round(st.mean(r["true_events"] for r in g), 1),
            seq3_signatures_mean=round(st.mean(r["seq3_signatures"] for r in g), 1),
            rdp_events_mean=round(st.mean(r["rdp_events"] for r in g), 1),
            rdp_two_method_mean=round(st.mean(r["rdp_events_two_or_more_methods"] for r in g), 1),
            seq3_over_true=round(st.mean(r["seq3_over_true"] for r in g), 3),
            rdp_over_true=round(st.mean(r["rdp_over_true"] for r in g), 3),
            rdp_two_method_over_true=round(st.mean(r["rdp_two_method_over_true"] for r in g), 3),
            rdp_seconds_max=max(r["rdp_seconds"] for r in g)))
    if not srows:
        print("no simulated replicates parsed, so no summary by rate: "
              "the known-truth arm of the comparison is not available")
    out2 = os.path.join(TAB, "rdp5_vs_3seq_summary.csv")
    if srows:
        with open(out2, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(srows[0]))
            w.writeheader(); w.writerows(srows)
        print(f"wrote {out2}")
    for r in srows:
        print("  rho {rho_per_site:<8} reps {replicates}  K {true_events_mean:<7} "
              "3SEQ {seq3_signatures_mean:<7} RDP {rdp_events_mean:<7} "
              "RDP2+ {rdp_two_method_mean:<7} | RDP/K {rdp_over_true:<6} "
              "RDP2+/K {rdp_two_method_over_true:<6} 3SEQ/K {seq3_over_true}".format(**r))

    if real:
        inc = os.path.join(TAB, "recomb_event_incidence.csv")
        keys, recips = {}, set()
        with open(inc) as fh:
            for row in csv.DictReader(fh):
                keys.setdefault(row["criterion"], set()).add(row["event_key"])
                recips.add(row["recipient"])
        real["seq3_flagged_sequences"] = len(recips)
        real["seq3_signature_exact_with_parent_pair"] = len(keys["signature_exact"])
        real["seq3_strain_pair_bp"] = len(keys["strain_pair_bp"])
        out4 = os.path.join(TAB, "rdp5_real_events.csv")
        with open(out4, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["event", "begin", "end", "wraps_origin",
                                               "recombinant", "recombinant_flagged",
                                               "n_methods"])
            w.writeheader()
            for e in real_events:
                w.writerow(dict(event=e["event"], begin=e["begin"], end=e["end"],
                                wraps_origin=e["begin"] > e["end"],
                                recombinant=e["recombinant"],
                                recombinant_flagged=e["flagged"],
                                n_methods=e["n_methods"]))
        print(f"wrote {out4}")
        out3 = os.path.join(TAB, "rdp5_real_alignment.csv")
        with open(out3, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(real))
            w.writeheader(); w.writerow(real)
        print(f"\nwrote {out3}")
        print("  real 933-genome alignment: RDP5CL reports "
              f"{real['rdp_events']} unique events "
              f"({real['rdp_recombinant_sequences']} distinct recombinant sequences), "
              f"{real['rdp_seconds']:.0f} s")
    else:
        problems.append("no run for the real alignment")

    if problems:
        print("\nproblems:")
        for p in problems:
            print("  " + p)


if __name__ == "__main__":
    main()
