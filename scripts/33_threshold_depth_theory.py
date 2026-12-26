#!/usr/bin/env python3
"""Threshold-defined groups on a clock-like tree: what depth alone gives.

Theory (see notes/23_identity_threshold_depth.md). Let a rooted tree carry a
clade diameter delta(v) = largest patristic distance between two tips below v
(delta(tip) = 0), and let a grouping be "complete linkage at distance T", where
distance = rate * patristic time, so T = theta / rate.

  R1  On an ultrametric tree the partition is exactly the set of maximal clades
      with delta <= T, and the number of groups is
          K(T) = 1 + sum over internal v with delta(v) > T of (k_v - 1)
      (k_v = number of children). That is the lineages-through-time count at
      height T/2: known object, new only in what T is made of.
  R2  The number of apparent group changes is K(T) - 1, one per group root edge,
      so the change rate per lineage-year is (K(T) - 1) / L = G(T) / L, where
      G(T) = sum_{delta(v) > T} (k_v - 1) is the binary-equivalent node-depth
      survival function.
  R3  Two partitions on the same tree with thresholds T1 <= T2 are NESTED:
      the coarse partition's boundary edges are a subset of the fine one's.
      Hence  combinations N = K(T1)  and  coincident changes
      Delta = s_cap + s_rep - s_joint = K(T2) - 1  exactly. In terms of edges,
      a change edge is shared iff delta(child) <= T1 < T2 < delta(parent).

This script checks R1-R3 (and the Kingman closed form for E[K]) numerically:
  A. SymPy exact-rational enumeration on random small trees (R1 count identity,
     R3 nestedness), no floating point.
  B. Random ultrametric trees: scipy complete linkage vs the clade cut.
  C. Real MSV tree: clade cut vs complete linkage on patristic distances, and
     R3 against the parsimony code of scripts/31.
  D. Kingman: SymPy exact CTMC for E[A_n(t)] vs the Tavare (1984) closed form.

Usage: python3 scripts/33_threshold_depth_theory.py [--out DIR]
Needs numpy, scipy, sympy, dendropy (scripts/31 is imported for the tree reader
and the Sankoff parsimony).
"""
import argparse, csv, importlib.util, os, random, sys
import numpy as np
import sympy as sp
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("m31", os.path.join(HERE, "31_module_combination_theory.py"))
m31 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m31)


# ------------------------------------------------------------ tree functions
def diameters(T):
    """delta(v) for every node, any rational/float branch lengths."""
    N, ln, ch = T["N"], T["length"], T["children"]
    down = [0] * N; dia = [0] * N
    for v in T["postorder"]:
        hs = sorted([down[c] + ln[c] for c in ch[v]], reverse=True)
        down[v] = hs[0]
        dia[v] = max([hs[0] + (hs[1] if len(hs) > 1 else 0)] + [dia[c] for c in ch[v]])
    return dia


def clade_cut(T, dia, thr):
    """labels of the maximal clades with delta <= thr."""
    n, N, par = T["n"], T["N"], T["parent"]
    top = np.full(N, -1)
    for v in reversed(T["postorder"]):          # parents before children
        if v == T["root"]:
            top[v] = v if dia[v] <= thr else -1
        else:
            top[v] = top[par[v]] if top[par[v]] != -1 else (v if dia[v] <= thr else -1)
    for i in range(n):                          # tips are not in postorder
        p = par[i]
        top[i] = top[p] if top[p] != -1 else i       # delta(tip) = 0 <= thr
    _, lab = np.unique(top[:n], return_inverse=True)
    return lab


def K_formula(T, dia, thr):
    return 1 + sum(len(T["children"][v]) - 1 for v in T["postorder"] if dia[v] > thr)


def edge_counts(T, dia, thr1, thr2):
    """EDGE-level counts. one = edges entering a maximal clade (delta(child) <=
    thr1 < delta(parent)); both = edges that enter a group at both thresholds.
    Not the parsimony Delta: with nested cuts a coarse boundary can sit on a
    node whose children are the fine groups, and parsimony absorbs it."""
    both = one = 0
    for c in range(T["N"]):
        if c == T["root"]:
            continue
        p = T["parent"][c]
        if dia[c] <= thr1 < dia[p]:
            one += 1
            if dia[c] <= thr1 and dia[p] > thr2:
                both += 1
    return both, one


def patristic(T):
    n, ln, ch = T["n"], T["length"], T["children"]
    D = np.zeros((n, n)); dist = {}
    for v in T["postorder"]:
        parts = []
        for c in ch[v]:
            if c < n:
                parts.append((np.array([c]), np.array([float(ln[c])])))
            else:
                idx, d = dist.pop(c); parts.append((idx, d + float(ln[c])))
        for i in range(len(parts)):
            for j in range(i + 1, len(parts)):
                a, da = parts[i]; b, db = parts[j]
                D[np.ix_(a, b)] = da[:, None] + db[None, :]; D[np.ix_(b, a)] = (da[:, None] + db[None, :]).T
        dist[v] = (np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts]))
    return D


def ari(a, b):
    _, ia = np.unique(a, return_inverse=True); _, ib = np.unique(b, return_inverse=True)
    C = np.zeros((ia.max() + 1, ib.max() + 1)); np.add.at(C, (ia, ib), 1)
    c2 = lambda x: x * (x - 1) / 2
    s, sa, sb, t = c2(C).sum(), c2(C.sum(1)).sum(), c2(C.sum(0)).sum(), c2(len(a))
    return 1.0 if sa == t and sb == t else (s - sa * sb / t) / (0.5 * (sa + sb) - sa * sb / t)


def random_tree(ntips, rng, ultrametric=True, exact=False, maxkids=3):
    """Random rooted tree as the T-dict used by scripts/31. Heights are random;
    with exact=True branch lengths are sympy Rationals."""
    # build by random agglomeration of lineages with random node heights
    nodes = list(range(ntips)); height = {i: 0 for i in nodes}
    children = {}; nxt = ntips
    tip_h = {i: (0 if ultrametric else sp.Rational(rng.randint(0, 3), 4)) for i in range(ntips)}
    height = dict(tip_h)
    cur = list(range(ntips)); h = max(height.values())
    while len(cur) > 1:
        k = min(len(cur), rng.randint(2, maxkids))
        pick = rng.sample(cur, k)
        h = max(h, max(height[p] for p in pick)) + sp.Rational(rng.randint(1, 8), 4)
        children[nxt] = pick; height[nxt] = h
        cur = [c for c in cur if c not in pick] + [nxt]; nxt += 1
    N = nxt; par = np.full(N, -1, dtype=int); length = [0] * N
    for v, cs in children.items():
        for c in cs:
            par[c] = v; length[c] = height[v] - height[c]
    post = sorted(children)                       # creation order is a valid postorder
    ch = [[] for _ in range(N)]
    for v, cs in children.items():
        ch[v] = list(cs)
    if not exact:
        length = [float(x) for x in length]
    return dict(n=ntips, N=N, parent=par, length=length, postorder=post, children=ch, root=post[-1])


# ----------------------------------------------------------------- checks
def check_A(rng, ntrees=300):
    """Exact-rational: R1 count identity and R3 nestedness on small trees,
    ultrametric and not."""
    bad = {"R1": 0, "R3_N": 0, "R3_delta": 0, "R3_edges": 0}; tested = 0
    for um in (True, False):
        for _ in range(ntrees):
            T = random_tree(rng.randint(3, 9), rng, ultrametric=um, exact=True)
            dia = diameters(T)
            levels = sorted(set(sp.nsimplify(x) for x in dia)) + [sp.Rational(1, 100)]
            grid = sorted(set(levels + [x + sp.Rational(1, 8) for x in levels]))
            for t1 in grid:
                lab = clade_cut(T, dia, t1)
                if lab.max() + 1 != K_formula(T, dia, t1):
                    bad["R1"] += 1
                for t2 in [g for g in grid if g >= t1][:6]:
                    cap = clade_cut(T, dia, t1); rep = clade_cut(T, dia, t2)
                    kf, kc = cap.max() + 1, rep.max() + 1
                    nj = len(set(zip(cap.tolist(), rep.tolist())))
                    Tf = dict(T); Tf["length"] = [float(x) for x in T["length"]]
                    sc, sr, sj, d = m31.coincident_changes(Tf, cap, rep)
                    both, one = edge_counts(T, dia, t1, t2)
                    tested += 1
                    bad["R3_N"] += int(nj != kf)
                    bad["R3_delta"] += int(d != kc - 1)
                    # edge-level: boundary edges = K when the root is not itself a group
                    bad["R3_edges"] += int(one != (kf if dia[T["root"]] > t1 else 0))
    return bad, tested


def check_B(rng, ntrees=200):
    """Float: complete linkage on patristic distances equals the clade cut on
    ultrametric trees (ARI = 1) -- and how often it does not on non-ultrametric
    ones."""
    out = {}
    for um in (True, False):
        n_bad = n_tot = 0; worst = 1.0
        for _ in range(ntrees):
            T = random_tree(rng.randint(5, 40), rng, ultrametric=um, exact=False, maxkids=4)
            dia = diameters(T); D = patristic(T)
            Z = linkage(squareform(D, checks=False), "complete")
            for t in sorted(set(dia))[:-1]:
                for thr in (t, t + 1e-7):
                    lab_cl = fcluster(Z, thr, criterion="distance")
                    lab_cut = clade_cut(T, dia, thr)
                    a = ari(lab_cl, lab_cut); n_tot += 1; worst = min(worst, a)
                    n_bad += int(a < 1 - 1e-12)
        out["ultrametric" if um else "non-ultrametric"] = (n_bad, n_tot, worst)
    return out


def check_C(Tm, out_rows):
    """Real tree: R1, clade cut vs complete linkage on patristic distances, and
    R3 against the Sankoff parsimony of scripts/31."""
    dia = diameters(Tm); D = patristic(Tm)
    Z = linkage(squareform(D, checks=False), "complete")
    print(f"  real tree: {Tm['n']} tips; root-to-tip depth sd "
          f"{np.std(root_to_tip(Tm)):.2f} yr of mean {np.mean(root_to_tip(Tm)):.1f}")
    for thr in (150, 250, 350, 476.2, 550, 650, 715, 800, 1000, 1500):
        lab_cut = clade_cut(Tm, dia, thr); lab_cl = fcluster(Z, thr, criterion="distance")
        out_rows.append(dict(T_years=thr, K_clade=int(lab_cut.max() + 1), K_formula=K_formula(Tm, dia, thr),
                             K_complete_linkage=int(lab_cl.max() + 1), ARI=round(ari(lab_cut, lab_cl), 4)))
        print("   ", out_rows[-1])
    nest = []
    for t1, t2 in ((476.2, 634.9), (600, 700), (650, 760), (700, 715), (400, 900), (250, 1000)):
        cap = clade_cut(Tm, dia, t2); rep = clade_cut(Tm, dia, t1)      # cap coarse, rep fine
        sc, sr, sj, d = m31.coincident_changes(Tm, cap, rep)
        nj = len(set(zip(cap.tolist(), rep.tolist())))
        both, one = edge_counts(Tm, dia, t1, t2)
        nest.append(dict(T_fine=t1, T_coarse=t2, K_fine=int(rep.max() + 1), K_coarse=int(cap.max() + 1),
                         N_combinations=nj, Delta=int(d), shared_edges=both))
        print("   ", nest[-1])
    return nest


def root_to_tip(T):
    depth = np.zeros(T["N"])
    for v in reversed(T["postorder"]):
        for c in T["children"][v]:
            depth[c] = depth[v] + T["length"][c]
    return depth[:T["n"]]


# ----------------------------------------------------------------- Kingman
def kingman_EA_closed(n, t):
    """E[A_n(t)] from Tavare (1984): P(A_n(t)=j) = sum_{k=j}^n e^{-k(k-1)t/2}
    (2k-1)(-1)^{k-j} j_(k-1) n_[k] / (j! (k-j)! n_(k)), j_(m) rising factorial,
    n_[k] falling, n_(k) rising. t in coalescent units (2N generations)."""
    import mpmath as mp
    mp.mp.dps = 50
    tot = mp.mpf(0)
    for j in range(1, n + 1):
        pj = mp.mpf(0)
        for k in range(j, n + 1):
            term = mp.exp(-mp.mpf(k) * (k - 1) * t / 2) * (2 * k - 1) * (-1) ** (k - j)
            term *= mp.rf(j, k - 1) * mp.ff(n, k) / (mp.factorial(j) * mp.factorial(k - j) * mp.rf(n, k))
            pj += term
        tot += j * pj
    return float(tot)


def kingman_EA_sympy(n, t):
    """Exact E[A_n(t)] from the pure-death CTMC with rates k(k-1)/2, by sympy
    matrix exponential (no closed form assumed)."""
    Q = sp.zeros(n, n)                       # state k=1..n -> index k-1
    for k in range(2, n + 1):
        r = sp.Rational(k * (k - 1), 2)
        Q[k - 1, k - 1] = -r; Q[k - 1, k - 2] = r
    P0 = sp.zeros(1, n); P0[0, n - 1] = 1
    Pt = P0 * (Q * sp.Rational(t)).exp()
    return float(sum((k + 1) * Pt[0, k] for k in range(n)))


def kingman_EA_mc(n, t, reps, rng):
    cnt = 0
    for _ in range(reps):
        k, s = n, 0.0
        while k > 1:
            s += rng.expovariate(k * (k - 1) / 2)
            if s > t:
                break
            k -= 1
        cnt += k
    return cnt / reps


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tree", default="results/msv_timetree.nex")
    ap.add_argument("--out", default="results/tables")
    ap.add_argument("--seed", type=int, default=20261207)
    a = ap.parse_args()
    rng = random.Random(a.seed); os.makedirs(a.out, exist_ok=True)

    print("A. exact-rational checks, random small trees (SymPy Rationals)")
    bad, tested = check_A(rng)
    print("  violations:", bad, "over", tested, "(t1,t2) pairs")

    print("B. complete linkage vs clade cut, random trees")
    B = check_B(rng)
    for k, (nb, nt, w) in B.items():
        print(f"  {k}: partitions differing {nb}/{nt}, worst ARI {w:.3f}")

    print("C. real MSV tree")
    Tm = m31.load_tree(a.tree)
    rows = []; nest = check_C(Tm, rows)
    with open(os.path.join(a.out, "threshold_depth_clade_cut_real_tree.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    with open(os.path.join(a.out, "threshold_depth_nestedness_real_tree.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(nest[0])); w.writeheader(); w.writerows(nest)

    print("D. Kingman E[A_n(t)]: closed form vs SymPy CTMC vs Monte Carlo")
    krows = []
    mc_rng = random.Random(a.seed + 1)
    for n, t in ((4, "1/2"), (6, "1/3"), (10, "1/10"), (10, "1")):
        tf = float(sp.Rational(t))
        cf = kingman_EA_closed(n, tf); sy = kingman_EA_sympy(n, t); mc = kingman_EA_mc(n, tf, 200000, mc_rng)
        krows.append(dict(n=n, t=t, closed=round(cf, 6), sympy_exact=round(sy, 6), monte_carlo=round(mc, 4)))
        print("   ", krows[-1])
    with open(os.path.join(a.out, "threshold_depth_kingman_check.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(krows[0])); w.writeheader(); w.writerows(krows)


if __name__ == "__main__":
    main()
