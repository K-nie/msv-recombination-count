#!/usr/bin/env python3
"""How many capsid x replication module combinations should a sample of genomes
carry, and what does the observed number bound?

`notes/18_module_statistics.md` establishes that fewer module combinations are
occupied than a phylogeny-aware null predicts (20 observed against a null
median of 51, p = 0.001). That is a rejection and nothing more: the null's
switch rate was calibrated by matching the marginal module-size distribution,
and a rejection against a calibrated null cannot be turned into a statement
about how fast modules are exchanged. This script replaces the simulated null
with an expression, so the same count becomes an estimator.

WHAT IS DERIVED (all three checked numerically; see notes/20)

1. The model. On the rooted dated tree, a lineage carries a pair of labels
   (capsid module, replication module). Capsid-side exchanges occur along every
   lineage as a Poisson process of rate lam_c per lineage-year and replace the
   capsid label by a draw from a fixed distribution pi_c; the replication side
   is the same process at rate lam_r, independent of the capsid process. This
   is two parent-independent (Felsenstein-1981) label processes on one tree, and
   it is the formal version of free module exchange: a lineage's capsid label
   says nothing about its replication label.

2. Exact expectation, finite number of modules.

       E[N] = sum over the kc*kr candidate pairs of P(pair occupied),

   each term from one Felsenstein pruning pass on the product chain with the
   target pair absorbed at the tips. Exact for the model given the tree.

3. The infinite-allele limit in closed form. If every exchange brings a module
   not already present, two tips share a combination exactly when no event lies
   on the path between them, so the number of distinct combinations equals the
   number of *realised* events plus one, and

       F(lam) = q(root) + sum over edges q(child) * (1 - exp(-lam * l_edge)),
       q(v)   = 1 - product over children c of [1 - exp(-lam l_c) q(c)],
       q(tip) = 1,

   where q(v) is the probability that some tip below v is reachable from v
   without crossing an event. F is the expected number of distinct labels for
   ONE process of rate lam, and also the expected number of distinct pairs for
   two independent processes with lam = lam_c + lam_r, because the pair process
   is the superposition. F is strictly increasing, hence invertible.

4. Consequences used here.
   (a) A prediction with no free parameters. Calibrate each side through the
       same function, F(lam_c) = K_cap and F(lam_r) = K_rep, and the prediction
       for the number of pairs is F(F^-1(K_cap) + F^-1(K_rep)): a function of
       the tree and the two observed module counts only.
   (b) An upper bound on the exchange rate. lam_tot = F^-1(N_obs), with the
       marginal estimate F^-1(K_cap) + F^-1(K_rep) for comparison.
   (c) A combinatorial envelope. A character whose states each occupy one
       connected block of the tree (a convex character) with K states needs
       exactly K-1 changes, so the common refinement of two such characters has
       at most K_cap + K_rep - 1 blocks and at least max(K_cap, K_rep). This is
       textbook (Steel 2016, convex characters) and is stated because it matters:
       with K_cap = 12 and K_rep = 17 no process in which modules are inherited
       clonally can put more than 28 combinations on this tree, so the null
       medians of 44-58 in notes/18 lie outside the achievable range and the
       deficit they measure is partly an artefact of a model that lets module
       labels recur independently all over the tree.

WHAT IS TESTED

   - N_obs against the free-exchange expectation, unconditionally and
     conditioned on the two observed module counts (the conditional version
     removes the rate calibration from the test entirely).
   - Delta = s_cap + s_rep - s_joint, the number of coincident module changes,
     where s is the parsimony score. All three scores are minima, so Delta does
     not depend on any one reconstruction.
   - Whether the module changes are explained by the dated tree's own clock
     (divergence past the 94% cut) or require a module from elsewhere.

Parsimony here is Sankoff's dynamic programme with unit costs, not Fitch:
the dated tree has 600 internal nodes for 933 tips and one node with 21
children, and Fitch's intersection rule is exact only for binary trees.

Usage:
    python3 scripts/31_module_combination_theory.py [--sims 400000] [--seed 20261207]

Writes results/tables/module_combination_theory.csv        (the headline test)
       results/tables/module_combination_validation.csv    (analytic vs simulation)
       results/tables/module_combination_grid.csv          (threshold x linkage)
       results/tables/module_combination_changes.csv        (per change edge)
       results/figures/module_combination_theory.png

Needs numpy, scipy, dendropy and matplotlib. dendropy and matplotlib are new to
the Python side of this repo; both are standard and are stated in notes/20.
"""
import argparse, csv, os, sys
import numpy as np
import dendropy
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.optimize import brentq

TREE = "results/msv_timetree.nex"
ALN = "data/processed/msv_935.aln.fasta"
PART = "results/tables/module_clusters_deterministic.csv"
PART_GREEDY = "results/tables/module_clusters.csv"
HALVES = {"cap": (173, 1229), "rep": (1403, 2584)}
MU = 1.26e-4          # substitutions per site per year, notes/14_dating.md
BASE_THRESH, BASE_METHOD = 0.94, "complete"
GRID_THRESH = [0.90, 0.92, 0.94, 0.96, 0.98]
GRID_METHOD = ["complete", "average", "single"]


# ------------------------------------------------------------------ tree

def load_tree(path):
    t = dendropy.Tree.get(path=path, schema="nexus", preserve_underscores=True,
                          rooting="default-rooted")
    labels = [nd.taxon.label for nd in t.leaf_node_iter()]
    idx = {lab: i for i, lab in enumerate(labels)}
    nxt = len(labels)
    for nd in t.postorder_node_iter():
        if nd.is_leaf():
            nd._i = idx[nd.taxon.label]
        else:
            nd._i = nxt; nxt += 1
    N = nxt
    parent = np.full(N, -1, dtype=int); length = np.zeros(N); post = []
    for nd in t.postorder_node_iter():
        if nd.parent_node is not None:
            parent[nd._i] = nd.parent_node._i
            length[nd._i] = 0.0 if nd.edge_length is None else max(0.0, nd.edge_length)
        if not nd.is_leaf():
            post.append(nd._i)
    children = [[] for _ in range(N)]
    for i in range(N):
        if parent[i] >= 0:
            children[parent[i]].append(i)
    return dict(n=len(labels), N=N, labels=labels, parent=parent, length=length,
                postorder=post, children=children, root=post[-1])


# ------------------------------------------------------- analytic expectations

def _apply(F, a, pi, axis):
    """One branch of the parent-independent kernel along `axis`:
    P_t(i->j) = e^{-a} delta_ij + (1 - e^{-a}) pi_j."""
    e = np.exp(-a)
    m = np.tensordot(F, pi, axes=([axis], [0]))
    return e * F + (1.0 - e) * np.expand_dims(m, axis)


def loglik_one(T, states, k, lam, pi):
    """Pruning log-likelihood of the observed labels for one side."""
    L = np.zeros((T["N"], k)); L[np.arange(T["n"]), states] = 1.0
    scale = 0.0
    for v in T["postorder"]:
        acc = np.ones(k)
        for c in T["children"][v]:
            acc *= _apply(L[c], lam * T["length"][c], pi, 0)
        s = acc.sum()
        if s <= 0:
            return -np.inf
        L[v] = acc / s; scale += np.log(s)
    return float(np.log(pi @ L[T["root"]]) + scale)


def expected_combinations_finite(T, kc, kr, lam_c, lam_r, pi_c, pi_r):
    """Exact E[number of distinct pairs] for finite module counts."""
    n, ncell = T["n"], kc * kr
    tipF = np.ones((ncell, kc, kr)); cells = np.arange(ncell)
    tipF[cells, cells // kr, cells % kr] = 0.0
    store = {}
    for v in T["postorder"]:
        acc = np.ones((ncell, kc, kr))
        for c in T["children"][v]:
            Fc = tipF if c < n else store.pop(c)
            G = _apply(Fc, lam_c * T["length"][c], pi_c, 1)
            G = _apply(G, lam_r * T["length"][c], pi_r, 2)
            acc *= G
        store[v] = acc
    Fr = store[T["root"]]
    p_abs = np.tensordot(np.tensordot(Fr, pi_c, axes=([1], [0])), pi_r, axes=([1], [0]))
    return float(np.sum(1.0 - p_abs))


def F_inf(T, lam):
    """Infinite-allele closed form: E[number of distinct labels among tips]."""
    q = np.ones(T["N"])
    for v in T["postorder"]:
        p = 1.0
        for c in T["children"][v]:
            p *= 1.0 - np.exp(-lam * T["length"][c]) * q[c]
        q[v] = 1.0 - p
    tot = q[T["root"]]
    for v in range(T["N"]):
        if v != T["root"]:
            tot += q[v] * (1.0 - np.exp(-lam * T["length"][v]))
    return float(tot)


def F_inv(T, target, lo=1e-9, hi=1.0):
    return float(np.exp(brentq(lambda lx: F_inf(T, np.exp(lx)) - target,
                               np.log(lo), np.log(hi), xtol=1e-12)))


# ------------------------------------------------------------------ parsimony

def sankoff(T, states, k):
    """Exact small-parsimony score with unit costs, any branching order."""
    BIG = 1e9
    g = np.zeros((T["N"], k))
    for i in range(T["n"]):
        g[i] = BIG; g[i, int(states[i])] = 0.0
    for v in T["postorder"]:
        acc = np.zeros(k)
        for c in T["children"][v]:
            gc = g[c]; acc += np.minimum(gc, 1.0 + gc.min())
        g[v] = acc
    return float(g[T["root"]].min()), g


def reconstruct(T, states, k):
    """One most-parsimonious assignment that keeps the parent's state wherever
    that is optimal, plus the edges carrying a change."""
    score, g = sankoff(T, states, k)
    assign = np.full(T["N"], -1, dtype=int)
    assign[T["root"]] = int(np.argmin(g[T["root"]]))
    for v in reversed(T["postorder"]):
        pv = assign[v]
        for c in T["children"][v]:
            gc = g[c]
            assign[c] = pv if gc[pv] <= 1.0 + gc.min() + 1e-9 else int(np.argmin(gc))
    for i in range(T["n"]):
        assign[i] = int(states[i])
    edges = [c for c in range(T["N"]) if c != T["root"] and assign[c] != assign[T["parent"][c]]]
    return score, assign, edges


def coincident_changes(T, cap, rep):
    """Delta = s_cap + s_rep - s_joint, the number of module changes that happen
    on both sides at once. Every term is a parsimony minimum, so Delta does not
    depend on which most-parsimonious reconstruction is chosen."""
    kc, kr = cap.max() + 1, rep.max() + 1
    pairs = sorted(set(zip(cap.tolist(), rep.tolist())))
    pm = {p: i for i, p in enumerate(pairs)}
    joint = np.array([pm[(a, b)] for a, b in zip(cap.tolist(), rep.tolist())])
    sc, _ = sankoff(T, cap, kc); sr, _ = sankoff(T, rep, kr)
    sj, _ = sankoff(T, joint, len(pairs))
    return sc, sr, sj, sc + sr - sj


# ------------------------------------------------------------------ simulation

def simulate(T, lam_c, lam_r, nsim, rng, block=20000):
    """Forward simulation of the infinite-allele free-exchange process.
    Returns per-replicate (pairs, capsid labels, replication labels,
    coincident-change Delta, edges changed on both sides)."""
    N, n = T["N"], T["n"]
    pre = [c for v in reversed(T["postorder"]) for c in T["children"][v]]
    par, ln = T["parent"], T["length"]
    res = []; done = 0
    while done < nsim:
        b = min(block, nsim - done); done += b
        cc = rng.random((N, b)) < (1 - np.exp(-lam_c * ln))[:, None]
        rc = rng.random((N, b)) < (1 - np.exp(-lam_r * ln))[:, None]
        C = np.zeros((N, b), dtype=np.int32); R = np.zeros((N, b), dtype=np.int32)
        for c in pre:
            p = par[c]
            C[c] = np.where(cc[c], c, C[p]); R[c] = np.where(rc[c], c, R[p])
        out = np.empty((b, 5), dtype=np.int64)
        out[:, 4] = np.sum(cc & rc, axis=0)
        for s in range(b):
            ct_, rt_ = C[:n, s], R[:n, s]
            _, ci = np.unique(ct_, return_inverse=True)
            _, ri = np.unique(rt_, return_inverse=True)
            out[s, 0] = len(set(zip(ci.tolist(), ri.tolist())))
            out[s, 1] = ci.max() + 1; out[s, 2] = ri.max() + 1
            out[s, 3] = 0
        res.append(out)
    return np.vstack(res)


def delta_for_draws(T, lam_c, lam_r, ndraw, kc_obs, kr_obs, rng, tries=200000):
    """Delta under the free-exchange process, conditioned on reproducing the
    observed module counts. Parsimony is run per retained draw, so this is kept
    separate from the bulk simulation."""
    N, n = T["N"], T["n"]
    pre = [c for v in reversed(T["postorder"]) for c in T["children"][v]]
    par, ln = T["parent"], T["length"]
    pc = 1 - np.exp(-lam_c * ln); pr = 1 - np.exp(-lam_r * ln)
    got = []
    for _ in range(tries):
        if len(got) >= ndraw:
            break
        cc = rng.random(N) < pc; rc = rng.random(N) < pr
        C = np.zeros(N, dtype=np.int64); R = np.zeros(N, dtype=np.int64)
        for c in pre:
            p = par[c]
            C[c] = c if cc[c] else C[p]; R[c] = c if rc[c] else R[p]
        _, ci = np.unique(C[:n], return_inverse=True)
        _, ri = np.unique(R[:n], return_inverse=True)
        if ci.max() + 1 != kc_obs or ri.max() + 1 != kr_obs:
            continue
        sc, sr, sj, d = coincident_changes(T, ci, ri)
        got.append((len(set(zip(ci.tolist(), ri.tolist()))), d, int(np.sum(cc & rc))))
    return np.array(got)


# ------------------------------------------------------------------ sequences

def read_fasta(path):
    names, seqs, cur = [], [], []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur)); cur = []
            names.append(line[1:].split()[0])
        else:
            cur.append(line)
    seqs.append("".join(cur))
    return names, seqs


def identity_matrix(M):
    """Pairwise identity over columns where neither sequence has a gap or an N,
    the criterion used for the strain assignment (Muhire et al. 2013), and the
    same one as scripts/module_association.py."""
    ok = ~((M == ord("-")) | (M == ord("N")))
    n = M.shape[0]; I = np.zeros((n, n))
    for i in range(n):
        shared = ok[i] & ok
        denom = shared.sum(1)
        I[i] = np.where(denom > 0, ((M[i] == M) & shared).sum(1) / np.maximum(denom, 1), 0.0)
    return I


def patristic_years(T):
    N, n = T["N"], T["n"]
    depth = np.zeros(N)
    for v in reversed(T["postorder"]):
        for c in T["children"][v]:
            depth[c] = depth[v] + T["length"][c]
    par = T["parent"]
    paths = []
    for i in range(n):
        s = []; v = i
        while v != -1:
            s.append(v); v = par[v]
        paths.append(s)
    sets = [set(p) for p in paths]
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            for a in paths[i]:
                if a in sets[j]:
                    D[i, j] = D[j, i] = depth[i] + depth[j] - 2 * depth[a]
                    break
    return D


def read_partition(path, labels):
    rows = list(csv.DictReader(open(path)))
    d = {r["genome"]: (r["cap_group"], r["rep_group"]) for r in rows}
    missing = [g for g in labels if g not in d]
    if missing:
        raise SystemExit(f"{len(missing)} tips absent from {path}")
    out = []
    for j in (0, 1):
        vals = sorted({d[g][j] for g in labels})
        out.append(np.array([vals.index(d[g][j]) for g in labels]))
    return out[0], out[1]


# ------------------------------------------------------------------ driver

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sims", type=int, default=400000)
    ap.add_argument("--cond-draws", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261207)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    os.makedirs("results/tables", exist_ok=True)
    os.makedirs("results/figures", exist_ok=True)

    T = load_tree(TREE)
    L = float(T["length"].sum())
    print(f"{T['n']} tips, {len(T['postorder'])} internal nodes, "
          f"{L:.1f} lineage-years of branch length, "
          f"largest polytomy {max(len(c) for c in T['children'])} children")

    cap, rep = read_partition(PART, T["labels"])
    kc, kr = int(cap.max() + 1), int(rep.max() + 1)
    nobs = len(set(zip(cap.tolist(), rep.tolist())))
    print(f"baseline partition ({BASE_METHOD} linkage at {BASE_THRESH}): "
          f"{kc} capsid and {kr} replication modules, {nobs} combinations occupied")

    # --- the two calibrations of the same model, and what each predicts
    pic = np.bincount(cap, minlength=kc) / T["n"]
    pir = np.bincount(rep, minlength=kr) / T["n"]
    lam_c, lam_r = F_inv(T, kc), F_inv(T, kr)
    pred = F_inf(T, lam_c + lam_r)
    bound_hi, bound_lo = kc + kr - 1, max(kc, kr)
    lam_from_pairs = F_inv(T, nobs)
    print(f"\nfree exchange, calibrated through F on the module counts alone:")
    print(f"  lam_cap {lam_c:.3e}/lineage-yr ({lam_c*L:.1f} events on the tree), "
          f"lam_rep {lam_r:.3e} ({lam_r*L:.1f})")
    print(f"  E[combinations] = {pred:.2f};  observed {nobs};  obs/pred {nobs/pred:.3f}")
    print(f"  clonal-inheritance envelope: {bound_lo} to {bound_hi} combinations")
    print(f"  lam_tot from the combination count: {lam_from_pairs:.3e} "
          f"vs {lam_c+lam_r:.3e} from the two margins (ratio {lam_from_pairs/(lam_c+lam_r):.3f})")

    # finite-module version of the same prediction, as a check on the limit
    pred_fin_emp = expected_combinations_finite(T, kc, kr, lam_c, lam_r, pic, pir)
    pred_fin_uni = expected_combinations_finite(T, kc, kr, lam_c, lam_r,
                                                np.full(kc, 1/kc), np.full(kr, 1/kr))
    ml = {}
    from scipy.optimize import minimize_scalar
    for tag, st, k, pi in (("cap_emp", cap, kc, pic), ("rep_emp", rep, kr, pir),
                           ("cap_uni", cap, kc, np.full(kc, 1/kc)),
                           ("rep_uni", rep, kr, np.full(kr, 1/kr))):
        r = minimize_scalar(lambda lx: -loglik_one(T, st, k, np.exp(lx), pi),
                            bounds=(np.log(1e-6), np.log(1.0)), method="bounded")
        ml[tag] = (float(np.exp(r.x)), -float(r.fun))
    print(f"\nfinite-module version of the same model, at the same rates:")
    print(f"  E[combinations] with the observed module frequencies as pi: {pred_fin_emp:.2f}")
    print(f"  E[combinations] with uniform pi:                            {pred_fin_uni:.2f}")
    print(f"  for reference, maximum-likelihood rates for the same finite model:")
    for tag in ("cap_emp", "rep_emp", "cap_uni", "rep_uni"):
        print(f"    {tag}: lam {ml[tag][0]:.3e}, logL {ml[tag][1]:.2f}")

    # --- coincident changes
    sc, sr, sj, delta = coincident_changes(T, cap, rep)
    print(f"\nparsimony: {sc:.0f} capsid changes (minimum {kc-1}), "
          f"{sr:.0f} replication changes (minimum {kr-1}), joint {sj:.0f}")
    print(f"  coincident changes Delta = {delta:.0f}")

    # --- simulation: validation, then the tests
    print(f"\nvalidating the analytic expectations against forward simulation")
    val = []
    for lc, lr in [(1e-4, 1e-4), (lam_c, lam_r), (5e-4, 5e-4), (1e-3, 2e-3), (3e-3, 3e-3)]:
        S = simulate(T, lc, lr, 2000, rng)
        E = F_inf(T, lc + lr); m = S[:, 0].mean(); se = S[:, 0].std(ddof=1) / np.sqrt(len(S))
        val.append(dict(lam_cap=lc, lam_rep=lr, analytic_pairs=round(E, 4),
                        sim_pairs_mean=round(float(m), 4), sim_se=round(float(se), 4),
                        z=round(float((m - E) / se), 3),
                        analytic_cap_labels=round(F_inf(T, lc), 4),
                        sim_cap_labels=round(float(S[:, 1].mean()), 4),
                        analytic_rep_labels=round(F_inf(T, lr), 4),
                        sim_rep_labels=round(float(S[:, 2].mean()), 4),
                        replicates=len(S)))
        print(f"  lam=({lc:.3e},{lr:.3e}): analytic {E:8.3f}  simulated {m:8.3f} +- {se:.3f}  z={val[-1]['z']:+.2f}")

    print(f"\nnull distributions at the calibrated rates ({a.sims} replicates)")
    S = simulate(T, lam_c, lam_r, a.sims, rng)
    Np, Kc, Kr, _, Co = S.T
    p_un = (1 + np.sum(Np <= nobs)) / (len(Np) + 1)
    sel = (Kc == kc) & (Kr == kr)
    Nc = Np[sel]
    p_cond = (1 + np.sum(Nc <= nobs)) / (sel.sum() + 1)
    print(f"  unconditional: mean {Np.mean():.2f}, 95% [{np.percentile(Np,2.5):.0f}, {np.percentile(Np,97.5):.0f}], "
          f"p(N<={nobs}) = {p_un:.3g}")
    print(f"  conditioned on {kc} and {kr} modules ({sel.sum()} draws): mean {Nc.mean():.2f}, "
          f"95% [{np.percentile(Nc,2.5):.0f}, {np.percentile(Nc,97.5):.0f}], min {Nc.min()}, "
          f"p(N<={nobs}) = {p_cond:.3g}")
    print(f"  coincident edges, unconditional: mean {Co.mean():.3f}, "
          f"p(>= observed) = {(1+np.sum(Co>=delta))/(len(Co)+1):.3g}")

    D = delta_for_draws(T, lam_c, lam_r, a.cond_draws, kc, kr, rng)
    p_delta = (1 + np.sum(D[:, 1] >= delta)) / (len(D) + 1)
    print(f"  Delta under free exchange, conditioned ({len(D)} draws): mean {D[:,1].mean():.3f}, "
          f"max {D[:,1].max()}, observed {delta:.0f}, p = {p_delta:.3g}")

    # --- threshold x linkage grid
    print(f"\nthreshold x linkage grid")
    names, seqs = read_fasta(ALN)
    order = {nm: i for i, nm in enumerate(names)}
    arr = np.frombuffer("".join(seqs).upper().encode(), dtype=np.uint8)
    arr = arr.reshape(len(seqs), -1)[np.array([order[g] for g in T["labels"]])]
    I = {h: identity_matrix(np.ascontiguousarray(arr[:, s-1:e]))
         for h, (s, e) in HALVES.items()}
    Z = {}
    for h in HALVES:
        dv = squareform(np.clip(1 - I[h], 0, None), checks=False)
        for m in GRID_METHOD:
            Z[(h, m)] = linkage(dv, method=m)
    grid = []
    print(f"  {'linkage':>9} {'thr':>5} {'Kc':>4} {'Kr':>4} {'Nobs':>5} {'pred':>7} {'obs/pred':>9} "
          f"{'envelope':>10} {'Delta':>6} {'lam_pairs':>10} {'lam_margins':>11} {'ratio':>6}")
    for m in GRID_METHOD:
        for thr in GRID_THRESH:
            c = fcluster(Z[("cap", m)], 1 - thr, criterion="distance") - 1
            r = fcluster(Z[("rep", m)], 1 - thr, criterion="distance") - 1
            k1, k2 = int(c.max() + 1), int(r.max() + 1)
            no = len(set(zip(c.tolist(), r.tolist())))
            l1, l2 = F_inv(T, k1), F_inv(T, k2)
            pr_ = F_inf(T, l1 + l2); lp = F_inv(T, no)
            s1, s2, sjj, dl = coincident_changes(T, c, r)
            grid.append(dict(linkage=m, threshold=thr, k_cap=k1, k_rep=k2, n_obs=no,
                             pred_free_exchange=round(pr_, 3), obs_over_pred=round(no/pr_, 4),
                             envelope_low=max(k1, k2), envelope_high=k1 + k2 - 1,
                             changes_cap=int(s1), changes_rep=int(s2), changes_joint=int(sjj),
                             coincident_changes=int(dl),
                             lam_tot_from_pairs=lp, lam_tot_from_margins=l1 + l2,
                             rate_ratio=round(lp / (l1 + l2), 4)))
            print(f"  {m:>9} {thr:5.2f} {k1:4d} {k2:4d} {no:5d} {pr_:7.2f} {no/pr_:9.3f} "
                  f"{max(k1,k2):4d}-{k1+k2-1:<5d} {dl:6.0f} {lp:10.2e} {l1+l2:11.2e} {lp/(l1+l2):6.3f}")

    # --- is each module change what the dated tree's own clock predicts?
    print(f"\nper change edge: observed between-module identity against the clock")
    Dpat = patristic_years(T)
    rowsout = []
    for h, lab in (("cap", cap), ("rep", rep)):
        k = int(lab.max() + 1)
        score, assign, edges = reconstruct(T, lab, k)
        mem = [np.where(lab == mm)[0] for mm in range(k)]
        for e in sorted(edges, key=lambda x: -T["length"][x]):
            p, cm = assign[T["parent"][e]], assign[e]
            sub = np.ix_(mem[cm], mem[p])
            obs = float(I[h][sub].mean()); dm = float(Dpat[sub].mean())
            jc = 0.75 * np.exp(-4 * MU * dm / 3) + 0.25
            rowsout.append(dict(half=h, edge=int(e), edge_length_years=round(float(T["length"][e]), 2),
                                parent_module=int(p), child_module=int(cm),
                                n_tips_below=int(np.sum(np.array([assign[i] for i in range(T["n"])]) == cm)),
                                observed_identity=round(obs, 4),
                                mean_patristic_years=round(dm, 1),
                                clock_identity_jc=round(float(jc), 4),
                                observed_minus_clock=round(obs - float(jc), 4),
                                verdict=("more divergent than the tree allows" if obs < jc - 0.01
                                         else "as the clock predicts" if obs < jc + 0.01
                                         else "less divergent than the clock")))
    more = [r for r in rowsout if r["verdict"].startswith("more")]
    print(f"  {len(more)} of {len(rowsout)} change edges carry a module more divergent than the dated "
          f"tree allows; those are the exchange-like ones")
    for r in more:
        print(f"    {r['half']} edge {r['edge']} ({r['edge_length_years']:.0f} yr): "
              f"identity {r['observed_identity']:.4f} vs clock {r['clock_identity_jc']:.4f}")
    lam_exch = len(more) / L
    print(f"  that is {len(more)} events over {L:.0f} lineage-years, "
          f"lam = {lam_exch:.2e} per lineage-year")

    # --- outputs
    with open("results/tables/module_combination_validation.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(val[0])); w.writeheader(); w.writerows(val)
    with open("results/tables/module_combination_grid.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(grid[0])); w.writeheader(); w.writerows(grid)
    with open("results/tables/module_combination_changes.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rowsout[0])); w.writeheader(); w.writerows(rowsout)
    head = dict(
        partition=os.path.basename(PART), k_cap=kc, k_rep=kr, n_observed=nobs,
        envelope_low=bound_lo, envelope_high=bound_hi,
        lam_cap=lam_c, lam_rep=lam_r, tree_length_years=L,
        pred_free_exchange=round(pred, 4), obs_over_pred=round(nobs / pred, 4),
        pred_finite_modules_empirical_pi=round(pred_fin_emp, 4),
        pred_finite_modules_uniform_pi=round(pred_fin_uni, 4),
        null_mean=round(float(Np.mean()), 4),
        null_lower_2p5=float(np.percentile(Np, 2.5)),
        null_upper_97p5=float(np.percentile(Np, 97.5)),
        p_unconditional=float(p_un), conditional_draws=int(sel.sum()),
        null_mean_conditional=round(float(Nc.mean()), 4),
        null_min_conditional=int(Nc.min()), p_conditional=float(p_cond),
        changes_cap=int(sc), changes_rep=int(sr), changes_joint=int(sj),
        coincident_changes=int(delta),
        coincident_null_mean=round(float(D[:, 1].mean()), 4), p_coincident=float(p_delta),
        lam_tot_from_pairs=lam_from_pairs, lam_tot_from_margins=lam_c + lam_r,
        rate_ratio=round(lam_from_pairs / (lam_c + lam_r), 4),
        exchange_like_changes=len(more), lam_exchange_like=lam_exch,
        replicates=int(a.sims), seed=a.seed)
    with open("results/tables/module_combination_theory.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(head)); w.writeheader(); w.writerow(head)

    # --- figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.1))
    v = np.array([[d["lam_cap"] + d["lam_rep"], d["analytic_pairs"], d["sim_pairs_mean"],
                   d["sim_se"]] for d in val])
    lams = np.geomspace(2e-5, 8e-3, 60)
    ax[0].plot(lams, [F_inf(T, x) for x in lams], "-", color="0.25",
               label="analytic, infinite alleles")
    ax[0].errorbar(v[:, 0], v[:, 2], yerr=1.96 * v[:, 3], fmt="o", ms=5, color="#c1442e",
                   capsize=3, label="forward simulation")
    ax[0].set_xscale("log"); ax[0].set_xlabel("total exchange rate $\\lambda_c+\\lambda_r$ (per lineage-year)")
    ax[0].set_ylabel("distinct module combinations"); ax[0].legend(frameon=False, fontsize=8)
    ax[0].set_title("a  the expression, checked against simulation", fontsize=9, loc="left")

    bins = np.arange(Np.min() - 0.5, Np.max() + 1.5)
    ax[1].hist(Np, bins=bins, color="0.8", label="free exchange, rate calibrated")
    ax[1].hist(Nc, bins=bins, color="#4c72b0", label=f"and conditioned on {kc}, {kr} modules")
    ax[1].axvline(nobs, color="#c1442e", lw=2, label=f"observed ({nobs})")
    ax[1].axvspan(bound_lo, bound_hi, color="#c1442e", alpha=0.07)
    ax[1].set_xlim(10, 45); ax[1].set_xlabel("distinct module combinations")
    ax[1].set_ylabel("replicates"); ax[1].legend(frameon=False, fontsize=8)
    ax[1].set_title("b  the test", fontsize=9, loc="left")

    g = [r for r in grid if r["linkage"] == "complete"]
    for m, mk in (("complete", "o"), ("average", "s"), ("single", "^")):
        gg = [r for r in grid if r["linkage"] == m]
        ax[2].plot([r["threshold"] for r in gg], [r["obs_over_pred"] for r in gg],
                   mk + "-", ms=4, label=m + " linkage")
    ax[2].axhline(1.0, color="0.6", lw=0.8)
    ax[2].set_ylim(0, 1.25); ax[2].set_xlabel("module identity threshold")
    ax[2].set_ylabel("observed / predicted combinations")
    ax[2].legend(frameon=False, fontsize=8)
    ax[2].set_title("c  dependence on the module definition", fontsize=9, loc="left")
    for x in ax:
        x.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig("results/figures/module_combination_theory.png", dpi=200)
    print("\nwrote results/tables/module_combination_{theory,validation,grid,changes}.csv")
    print("wrote results/figures/module_combination_theory.png")


if __name__ == "__main__":
    main()
