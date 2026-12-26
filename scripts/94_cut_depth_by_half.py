#!/usr/bin/env python3
"""Where the 94% identity cut sits on the dated tree, for each genome half.

Saves the analysis that notes/23 describes as exploratory and unsaved: mean
pairwise p-distance against patristic distance in years, for the capsid-side
and replication-side halves, the patristic depth at which mean p-distance
reaches 0.06 (the 94% cut), and the number of maximal clades the dated tree's
clade cut gives at that depth, set beside the observed module counts.

Identity is computed exactly as for the modules (scripts/31: columns where
neither sequence has a gap or an N, halves 173-1229 and 1403-2584). Patristic
distances and the clade cut come from scripts/31 and scripts/33.

  python3 scripts/94_cut_depth_by_half.py [--tree results/msv_timetree.nex]
      [--aln data/processed/msv_935.aln.fasta]
      [--modules results/tables/module_clusters_deterministic.csv]
      [--out results/tables] [--bins 16]

Writes cut_depth_by_half_bins.csv and cut_depth_by_half_summary.csv.
"""
import argparse, csv, importlib.util, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
def load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fn))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
m31 = load("m31", "31_module_combination_theory.py")
m33 = load("m33", "33_threshold_depth_theory.py")

def crossing(x, y, level):
    """First x at which y reaches level, by linear interpolation between points."""
    for i in range(1, len(x)):
        if y[i-1] < level <= y[i]:
            return x[i-1] + (level - y[i-1]) * (x[i] - x[i-1]) / (y[i] - y[i-1])
    return float("nan")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tree", default="results/msv_timetree.nex")
    ap.add_argument("--aln", default="data/processed/msv_935.aln.fasta")
    ap.add_argument("--modules", default="results/tables/module_clusters_deterministic.csv")
    ap.add_argument("--out", default="results/tables")
    ap.add_argument("--bins", type=int, default=16)
    ap.add_argument("--cut", type=float, default=0.06)
    a = ap.parse_args()

    T = m31.load_tree(a.tree)
    names, seqs = m31.read_fasta(a.aln)
    order = {nm: i for i, nm in enumerate(names)}
    missing = [g for g in T["labels"] if g not in order]
    assert not missing, f"{len(missing)} tree tips not in the alignment"
    arr = np.frombuffer("".join(seqs).upper().encode(), dtype=np.uint8).reshape(len(seqs), -1)
    arr = arr[np.array([order[g] for g in T["labels"]])]
    P = m33.patristic(T)
    dia = m33.diameters(T)
    iu = np.triu_indices(T["n"], 1)
    pat = P[iu]
    edges = np.linspace(0.0, pat.max() * (1 + 1e-12), a.bins + 1)
    which = np.digitize(pat, edges) - 1

    rows = list(csv.DictReader(open(a.modules)))
    lab = {r["genome"]: (r["cap_group"], r["rep_group"]) for r in rows}
    observed = {"cap": len({lab[g][0] for g in T["labels"] if g in lab}),
                "rep": len({lab[g][1] for g in T["labels"] if g in lab})}

    bins_out, summ = [], []
    print(f"tree: {T['n']} tips, deepest patristic distance {pat.max():.1f} years")
    for h, (s, e) in m31.HALVES.items():
        I = m31.identity_matrix(np.ascontiguousarray(arr[:, s-1:e]))
        p = 1.0 - I[iu]
        xs, ys = [], []
        for b in range(a.bins):
            sel = which == b
            if not sel.any(): continue
            x = float(pat[sel].mean()); y = float(p[sel].mean())
            xs.append(x); ys.append(y)
            bins_out.append(dict(half=h, bin=b, patristic_lo=round(edges[b], 1),
                                 patristic_hi=round(edges[b+1], 1), pairs=int(sel.sum()),
                                 mean_patristic_years=round(x, 1), mean_p_distance=round(y, 5)))
        Tcut = crossing(xs, ys, a.cut)
        Kcut = int(len(np.unique(m33.clade_cut(T, dia, Tcut)))) if np.isfinite(Tcut) else -1
        # patristic thresholds at which the clade cut returns the observed module count
        grid = np.arange(50.0, pat.max(), 5.0)
        Ks = np.array([m33.K_formula(T, dia, t) for t in grid])
        hit = grid[Ks == observed[h]]
        summ.append(dict(half=h, columns=f"{s}-{e}", p_cut=a.cut,
                         patristic_years_where_mean_p_reaches_cut=round(Tcut, 0),
                         clade_cut_groups_at_that_depth=Kcut,
                         observed_modules=observed[h],
                         patristic_years_giving_observed_count=(f"{hit.min():.0f}-{hit.max():.0f}" if hit.size else "none")))
        print(f"{h}: mean p reaches {a.cut} at {Tcut:.0f} patristic years; clade cut there gives "
              f"{Kcut} groups; observed {observed[h]} modules; the clade cut gives {observed[h]} groups "
              f"for T in {summ[-1]['patristic_years_giving_observed_count']} years")
    os.makedirs(a.out, exist_ok=True)
    for fn, data in (("cut_depth_by_half_bins.csv", bins_out), ("cut_depth_by_half_summary.csv", summ)):
        with open(os.path.join(a.out, fn), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(data[0])); w.writeheader(); w.writerows(data)
        print("wrote", os.path.join(a.out, fn))

if __name__ == "__main__":
    main()
