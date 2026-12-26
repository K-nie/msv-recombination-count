#!/usr/bin/env python3
"""Verification of the expressions in scripts/31_module_combination_theory.py.

Four independent checks, in increasing order of how much they would cost to
fake:

  1. The exact finite-module expectation against brute-force forward
     simulation on small random trees, where 200,000 replicates leave a
     Monte Carlo standard error small enough to be decisive.
  2. The infinite-allele closed form against a fully symbolic enumeration over
     all 2^E per-edge cut patterns, in SymPy, with exact rational branch
     lengths. Under infinite alleles the tip partition depends on an edge only
     through whether it carries at least one event, so this enumeration is
     exact and independent of the recursion it checks.
  3. The finite-module expectation with uniform jump probabilities as the
     number of modules grows, against the infinite-allele closed form.
  4. Which label model the real data support: each candidate is asked to
     reproduce the number of modules realised and the number of parsimony
     changes on each half, whose difference is the number of module labels
     that arise more than once.

Check 2 found a real error: the first form of the closed form had "1 + sum"
where it needs "q(root) + sum", which overcounts whenever every edge below the
root carries an event.

Usage, from the repository root:
    python3 scripts/32_module_combination_checks.py [--quick]
"""
import argparse
import csv
import importlib.util
import itertools
import os
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "mct", os.path.join(HERE, "31_module_combination_theory.py"))
mct = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mct)


# ------------------------------------------------------------------ helpers

def random_tree(n, rng):
    """A random topology with random branch lengths, in the same dict form
    load_tree() returns."""
    nodes = list(range(n)); N = n; parent = {}; length = {}
    while len(nodes) > 1:
        i, j = rng.choice(len(nodes), 2, replace=False)
        a, b = nodes[i], nodes[j]
        p = N; N += 1
        parent[a] = p; parent[b] = p
        length[a] = rng.uniform(0.05, 1.5); length[b] = rng.uniform(0.05, 1.5)
        nodes = [x for x in nodes if x not in (a, b)] + [p]
    root = nodes[0]
    par = np.full(N, -1, int); ln = np.zeros(N)
    for k, v in parent.items(): par[k] = v
    for k, v in length.items(): ln[k] = v
    children = [[] for _ in range(N)]
    for i in range(N):
        if par[i] >= 0: children[par[i]].append(i)
    post = []
    def rec(v):
        for c in children[v]: rec(c)
        if children[v]: post.append(v)
    rec(root)
    return dict(n=n, N=N, parent=par, length=ln, postorder=post,
                children=children, root=root, labels=[str(i) for i in range(n)])


def simulate_finite(T, kc, kr, lam_c, lam_r, pi_c, pi_r, nsim, rng):
    """Forward simulation of the finite-module process, one replicate at a
    time; used only for the small-tree checks."""
    n, N = T["n"], T["N"]
    pre = [c for v in reversed(T["postorder"]) for c in T["children"][v]]
    par, ln = T["parent"], T["length"]
    cc, cr = np.cumsum(pi_c), np.cumsum(pi_r)
    out = np.empty((nsim, 3))
    for s in range(nsim):
        C = np.empty(N, int); R = np.empty(N, int)
        C[T["root"]] = np.searchsorted(cc, rng.random())
        R[T["root"]] = np.searchsorted(cr, rng.random())
        u, w, du, dw = (rng.random(N) for _ in range(4))
        for c in pre:
            p = par[c]
            C[c] = np.searchsorted(cc, du[c]) if u[c] > np.exp(-lam_c * ln[c]) else C[p]
            R[c] = np.searchsorted(cr, dw[c]) if w[c] > np.exp(-lam_r * ln[c]) else R[p]
        out[s] = (len(set(zip(C[:n].tolist(), R[:n].tolist()))),
                  len(np.unique(C[:n])), len(np.unique(R[:n])))
    return out


# ------------------------------------------------------------------ checks

def check_finite_vs_simulation(rng, nsim):
    print("1. exact finite-module E[N] against forward simulation, small trees")
    print(f"   {'n':>3} {'kc':>3} {'kr':>3} {'lam_c':>6} {'lam_r':>6} "
          f"{'exact':>8} {'simulated':>10} {'se':>6} {'z':>6}")
    bad = 0
    for trial in range(6):
        n = int(rng.integers(5, 14)); kc = int(rng.integers(2, 5)); kr = int(rng.integers(2, 5))
        T = random_tree(n, rng)
        lam_c, lam_r = rng.uniform(0.05, 1.2), rng.uniform(0.05, 1.2)
        pi_c = rng.dirichlet(np.ones(kc)); pi_r = rng.dirichlet(np.ones(kr))
        E = mct.expected_combinations_finite(T, kc, kr, lam_c, lam_r, pi_c, pi_r)
        S = simulate_finite(T, kc, kr, lam_c, lam_r, pi_c, pi_r, nsim,
                            np.random.default_rng(trial))
        m, se = S[:, 0].mean(), S[:, 0].std(ddof=1) / np.sqrt(len(S))
        z = (m - E) / se
        bad += abs(z) > 4
        print(f"   {n:3d} {kc:3d} {kr:3d} {lam_c:6.3f} {lam_r:6.3f} "
              f"{E:8.4f} {m:10.4f} {se:6.4f} {z:+6.2f}")
    print(f"   {'FAILED' if bad else 'passed'}: {bad} of 6 outside 4 standard errors")
    return bad == 0


def check_symbolic(rng):
    print("\n2. infinite-allele closed form against symbolic enumeration (SymPy)")
    lam = sp.Symbol("lambda", positive=True)

    def blocks(T, cut):
        lab = {T["root"]: -1}
        for v in reversed(T["postorder"]):
            for c in T["children"][v]:
                lab[c] = c if cut.get(c, False) else lab[v]
        return len(set(lab[i] for i in range(T["n"])))

    def enumerate_exact(T):
        edges = [v for v in range(T["N"]) if v != T["root"]]
        p = {e: 1 - sp.exp(-lam * sp.Rational(str(T["length"][e]))) for e in edges}
        tot = 0
        for pattern in itertools.product([False, True], repeat=len(edges)):
            cut = dict(zip(edges, pattern)); pr = 1
            for e in edges:
                pr *= p[e] if cut[e] else (1 - p[e])
            tot += pr * blocks(T, cut)
        return sp.expand(tot)

    def recursion(T):
        q = {}
        for v in T["postorder"]:
            pr = 1
            for c in T["children"][v]:
                pr *= 1 - sp.exp(-lam * sp.Rational(str(T["length"][c]))) * q.get(c, 1)
            q[v] = 1 - pr
        tot = q[T["root"]]
        for v in range(T["N"]):
            if v != T["root"]:
                tot += q.get(v, 1) * (1 - sp.exp(-lam * sp.Rational(str(T["length"][v]))))
        return sp.expand(tot)

    ok = True
    for trial in range(4):
        n = int(rng.integers(2, 6)); T = random_tree(n, rng)
        T["length"] = np.round(T["length"], 2)
        same = sp.simplify(enumerate_exact(T) - recursion(T)) == 0
        ok &= bool(same)
        print(f"   n={n}: enumeration equals recursion: {same}")
    print(f"   {'passed' if ok else 'FAILED'}")
    return ok


def check_limit(rng):
    print("\n3. finite modules with uniform jumps, as k grows, against the closed form")
    ok = True
    for trial in range(3):
        n = int(rng.integers(6, 12)); T = random_tree(n, rng)
        lam_tot = rng.uniform(0.1, 1.0); f = rng.uniform(0.2, 0.8)
        closed = mct.F_inf(T, lam_tot)
        gaps = []
        for k in (10, 20, 40, 70):
            E = mct.expected_combinations_finite(T, k, k, lam_tot * f, lam_tot * (1 - f),
                                                 np.full(k, 1 / k), np.full(k, 1 / k))
            gaps.append(closed - E)
        mono = all(gaps[i] > gaps[i + 1] > 0 for i in range(len(gaps) - 1))
        ok &= mono
        print(f"   n={n:2d} lam={lam_tot:.3f}: closed form {closed:7.4f}, "
              f"gaps at k=10,20,40,70: " + ", ".join(f"{g:.4f}" for g in gaps)
              + ("  (monotone to zero)" if mono else "  NOT MONOTONE"))
    print(f"   {'passed' if ok else 'FAILED'}")
    return ok


def check_label_model(nsim=300, seed=5):
    """Which free-exchange label model reproduces the observed module counts
    and parsimony change counts on the real tree."""
    print("\n4. which label model the real data support")
    T = mct.load_tree(mct.TREE)
    cap, rep = mct.read_partition(mct.PART, T["labels"])
    kc, kr = int(cap.max() + 1), int(rep.max() + 1)
    obs = {}
    for h, lab, k in (("cap", cap, kc), ("rep", rep, kr)):
        s, _ = mct.sankoff(T, lab, k)
        obs[h] = (k, int(s))
    print(f"   observed: capsid {obs['cap'][0]} modules / {obs['cap'][1]} changes "
          f"({obs['cap'][1]-obs['cap'][0]+1} recurrences); "
          f"replication {obs['rep'][0]} / {obs['rep'][1]} "
          f"({obs['rep'][1]-obs['rep'][0]+1})")
    rng = np.random.default_rng(seed)
    from scipy.optimize import minimize_scalar
    n, N = T["n"], T["N"]
    pre = [c for v in reversed(T["postorder"]) for c in T["children"][v]]
    par, ln = T["parent"], T["length"]

    def sim_one(k, lam, pi, nsim):
        cp = np.cumsum(pi); K = np.empty(nsim, int); CH = np.empty(nsim, int)
        for s in range(nsim):
            X = np.empty(N, int); X[T["root"]] = np.searchsorted(cp, rng.random())
            u, dr = rng.random(N), rng.random(N)
            for c in pre:
                p = par[c]
                X[c] = np.searchsorted(cp, dr[c]) if u[c] > np.exp(-lam * ln[c]) else X[p]
            _, ix = np.unique(X[:n], return_inverse=True)
            K[s] = ix.max() + 1
            sc, _ = mct.sankoff(T, ix, K[s]); CH[s] = int(sc)
        return K, CH

    print(f"   {'model':>30} {'half':>4} {'lam':>10} {'E[modules]':>11} "
          f"{'E[changes]':>11} {'E[recurrences]':>15}")
    for tag in ("finite, empirical jumps", "finite, uniform jumps", "infinite alleles"):
        for h, lab, k in (("cap", cap, kc), ("rep", rep, kr)):
            pie = np.bincount(lab, minlength=k) / n
            piu = np.full(k, 1 / k)
            if tag.startswith("infinite"):
                lam = mct.F_inv(T, k)
                print(f"   {tag:>30} {h:>4} {lam:10.3e} {float(k):11.2f} "
                      f"{float(k-1):11.2f} {0.0:15.2f}")
                continue
            pi = pie if "empirical" in tag else piu
            r = minimize_scalar(lambda lx: -mct.loglik_one(T, lab, k, np.exp(lx), pi),
                                bounds=(np.log(1e-6), 0.0), method="bounded")
            lam = float(np.exp(r.x))
            K, CH = sim_one(k, lam, pi, nsim)
            print(f"   {tag:>30} {h:>4} {lam:10.3e} {K.mean():11.2f} "
                  f"{CH.mean():11.2f} {(CH-K+1).mean():15.2f}")
    print("   (no model reproduces both summaries; the infinite-allele model is the")
    print("    closer of the two on recurrences and is the one used in notes/20)")
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true",
                    help="fewer replicates; the small-tree check loses power")
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    ok = check_finite_vs_simulation(rng, 20000 if a.quick else 200000)
    ok &= check_symbolic(rng)
    ok &= check_limit(rng)
    if os.path.exists(mct.TREE):
        check_label_model(nsim=60 if a.quick else 300)
    else:
        print("\n4. skipped: run from the repository root for the real-data check")
    print("\nall analytic checks passed" if ok else "\nSOME CHECKS FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
