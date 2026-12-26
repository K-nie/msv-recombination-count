#!/usr/bin/env python3
"""Sequence-level test of the depth-only account of the module statistics.

Simulate the two genome halves down the real 933-tip dated tree under a strict
clock with NO exchange of any kind (each half Jukes-Cantor with gamma site
rates, independent given the tree), cluster each half exactly as the real
modules were made (complete linkage, 94% identity, scipy fcluster on 1 - p),
and compute the statistics of notes/18 and notes/20:

    K_cap, K_rep         module counts
    N                    occupied (capsid, replication) combinations
    Delta                s_cap + s_rep - s_joint (Sankoff parsimony, scripts/31)
    recur_*              s_h - (K_h - 1): changes beyond a clonal minimum
    n_shared_edges       edges carrying a change in both reconstructions
    frac_shared_below    among shared edges, fraction whose between-module
                         identity is above what a JC clock at 1.26e-4 predicts
                         (the "less divergent than the clock" verdict of notes/20)

Scenarios (all no-exchange):
    A     both halves at the dated-tree clock, 1.26e-4 /site/yr (notes/14)
    B     per-half effective rate fitted to the real p-vs-patristic relation
    C     per-half rate tuned so mean K_h is near the observed 12 and 17
    A_JC  as A with no site-rate heterogeneity
(B and C are in-sample calibrations; A is not.) The same statistics are
computed for the real alignment.

Usage: python3 scripts/34_threshold_depth_simulation.py --reps 60 --out DIR
"""
import argparse, csv, importlib.util, os
from multiprocessing import Pool
import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("m31", os.path.join(HERE, "31_module_combination_theory.py"))
m31 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m31)

HALVES = {"cap": (173, 1229), "rep": (1403, 2584)}
NSITE = {h: b - a + 1 for h, (a, b) in HALVES.items()}
THETA = 0.06
MU_TREE = 1.26e-4
G = {}


def init(treepath):
    T = m31.load_tree(treepath)
    G["T"] = T
    G["D"] = m31.patristic_years(T)
    G["pre"] = [c for v in reversed(T["postorder"]) for c in T["children"][v]]


def simulate_half(T, L, mu, alpha, rng):
    N, n = T["N"], T["n"]
    s = np.ones(L) if alpha is None else rng.gamma(alpha, 1.0 / alpha, size=L)
    seq = np.zeros((N, L), dtype=np.uint8)
    seq[T["root"]] = rng.integers(0, 4, L)
    for c in G["pre"]:
        p = T["parent"][c]
        pc = 0.75 * (1.0 - np.exp(-4.0 / 3.0 * mu * s * T["length"][c]))
        ch = rng.random(L) < pc
        seq[c] = np.where(ch, (seq[p] + rng.integers(1, 4, L)) % 4, seq[p])
    return seq[:n]


def p_matrix(seq):
    n, L = seq.shape
    X = (seq[:, :, None] == np.arange(4, dtype=np.uint8)).reshape(n, 4 * L).astype(np.float32)
    return 1.0 - (X @ X.T) / L


def groups(p):
    d = np.array(p, dtype=np.float64); np.fill_diagonal(d, 0.0); d = (d + d.T) / 2
    Z = linkage(squareform(d, checks=False), "complete")
    return fcluster(Z, THETA + 1e-9, criterion="distance") - 1


def jc_p(t, mu=MU_TREE):
    return 0.75 * (1.0 - np.exp(-4.0 / 3.0 * mu * t))


def analyse(cap, rep, pcap, prep):
    T, D = G["T"], G["D"]
    kc, kr = int(cap.max() + 1), int(rep.max() + 1)
    n_comb = len(set(zip(cap.tolist(), rep.tolist())))
    sc, sr, sj, delta = m31.coincident_changes(T, cap, rep)
    _, ac, ec = m31.reconstruct(T, cap, kc); _, ar, er = m31.reconstruct(T, rep, kr)
    shared = sorted(set(ec) & set(er))
    below = 0
    for e in shared:
        flags = []
        for st, assign, P in ((cap, ac, pcap), (rep, ar, prep)):
            a, b = assign[T["parent"][e]], assign[e]
            ia, ib = np.where(st == a)[0], np.where(st == b)[0]
            flags.append(P[np.ix_(ia, ib)].mean() < jc_p(D[np.ix_(ia, ib)].mean()))
        below += int(all(flags))
    return dict(K_cap=kc, K_rep=kr, N=n_comb, Delta=int(delta),
                recur_cap=int(sc - (kc - 1)), recur_rep=int(sr - (kr - 1)),
                n_shared_edges=len(shared),
                frac_shared_below_clock=(below / len(shared)) if shared else float("nan"))


def one_rep(args):
    scen, mu_c, mu_r, alpha, seed = args
    T = G["T"]; rng = np.random.default_rng(seed)
    sc = simulate_half(T, NSITE["cap"], mu_c, alpha, rng)
    sr = simulate_half(T, NSITE["rep"], mu_r, alpha, rng)
    pc, pr = p_matrix(sc), p_matrix(sr)
    out = analyse(groups(pc), groups(pr), pc, pr)
    out.update(scenario=scen, seed=int(seed))
    return out


def real_row(alnpath):
    names, seqs = m31.read_fasta(alnpath)
    T = G["T"]; pos = {nm: i for i, nm in enumerate(names)}
    order = np.array([pos[l] for l in T["labels"]])
    P, gr = {}, {}
    for h, (a, b) in HALVES.items():
        M = np.array([np.frombuffer(seqs[order[i]][a - 1:b].upper().encode(), dtype=np.uint8) for i in range(T["n"])])
        P[h] = 1.0 - m31.identity_matrix(M)
        gr[h] = groups(P[h])
    return analyse(gr["cap"], gr["rep"], P["cap"], P["rep"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tree", default="results/msv_timetree.nex")
    ap.add_argument("--aln", default="data/processed/msv_935.aln.fasta")
    ap.add_argument("--out", default="results/tables")
    ap.add_argument("--reps", type=int, default=60)
    ap.add_argument("--seed", type=int, default=20261207)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--rates", default="B=8.4e-5,9.3e-5;C=6.2e-5,9.0e-5")
    ap.add_argument("--alpha", type=float, default=1.0)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    init(a.tree)
    real = real_row(a.aln); real["scenario"] = "REAL"; real["seed"] = -1
    print("real alignment:", real, flush=True)
    scen = [("A", MU_TREE, MU_TREE, a.alpha)]
    for tok in a.rates.split(";"):
        name, rr = tok.split("="); mc, mr = (float(x) for x in rr.split(","))
        scen.append((name, mc, mr, a.alpha))
    scen.append(("A_JC", MU_TREE, MU_TREE, None))
    ss = np.random.SeedSequence(a.seed)
    jobs = []
    for (nm, mc, mr, al), sub in zip(scen, ss.spawn(len(scen))):
        for s in sub.generate_state(a.reps):
            jobs.append((nm, mc, mr, al, int(s)))
    with Pool(a.procs, initializer=init, initargs=(a.tree,)) as pool:
        rows = pool.map(one_rep, jobs, chunksize=1)
    rows.append(real)
    keys = ["scenario", "seed", "K_cap", "K_rep", "N", "Delta", "recur_cap", "recur_rep",
            "n_shared_edges", "frac_shared_below_clock"]
    with open(os.path.join(a.out, "threshold_depth_simulation_replicates.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    print("scenario   K_cap        K_rep        N            Delta        shared       recur_cap    recur_rep   (mean [min,max])")
    for nm in [s[0] for s in scen] + ["REAL"]:
        R = [r for r in rows if r["scenario"] == nm]
        fm = lambda k: f"{np.mean([r[k] for r in R]):5.1f}[{min(r[k] for r in R)},{max(r[k] for r in R)}]"
        print(f"{nm:8s} {fm('K_cap'):12s} {fm('K_rep'):12s} {fm('N'):12s} {fm('Delta'):12s} {fm('n_shared_edges'):12s} {fm('recur_cap'):12s} {fm('recur_rep')}")


if __name__ == "__main__":
    main()
