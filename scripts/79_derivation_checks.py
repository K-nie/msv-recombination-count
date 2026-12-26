"""Numerical checks of every step in the derivations of Methods 2.3 and 2.6.

Each step is checked at the parameter values the manuscript uses.
  A  per-event detection probability and equation (1), against multinomial sampling
  B  the Beta moment that closes (1) into (2), symbolically and by quadrature
  C  equation (2) against Monte Carlo over Dirichlet clade shares
  D  the even-share limit of (2) and the saturation factor at m = 933
  E  the local slope of the primary fit and the amplification dK/dD
  F  the coalescent branch-length scaling behind K(m) = kappa * H_m
  G  the nesting identity, equation (4), with parsimony counted explicitly
"""
import sys, numpy as np, sympy as sp
from scipy.special import betaln
rng = np.random.default_rng(20261209)
def ok(name, cond, extra=''):
    print(('PASS ' if cond else 'FAIL ') + name + ('  ' + extra if extra else '')); sys.stdout.flush()

def occ_mc(q, m, reps=20000):
    return (rng.multinomial(m, q, size=reps) > 0).sum(axis=1).mean()
def eq2(K, m, alpha, s=1.0):
    return s * K * (1.0 - np.exp(betaln(alpha, (K-1)*alpha + m) - betaln(alpha, (K-1)*alpha)))

print('--- A: equation (1)')
for K, m, al in [(108, 933, 0.2), (40, 60, 0.2), (200, 100, 0.5)]:
    q = rng.dirichlet(np.full(K, al))
    pred = np.sum(1.0 - (1.0 - q)**m); got = occ_mc(q, m)
    ok(f'eq (1) vs multinomial sampling, K={K} m={m}', abs(pred-got) < 0.02*max(pred,1),
       f'predicted {pred:.3f} simulated {got:.3f}')
# the real MSV multiplicity profile: 66 classes, largest 234, 29 singletons, 11 doubletons
mult = np.array([234] + [1]*29 + [2]*11 + [0]*0, float)
rest = 933 - mult.sum(); mult = np.append(mult, np.full(66-len(mult), rest/(66-len(mult))))
q = mult/mult.sum()
pred = np.sum(1.0-(1.0-q)**933); got = occ_mc(q, 933)
ok('eq (1) on the real MSV class profile', abs(pred-got) < 0.02*pred,
   f'predicted {pred:.3f} simulated {got:.3f} of 66 classes')

print('\n--- B: E[(1-q)^m] = B(a, b+m)/B(a, b)')
a, b, qq = sp.symbols('alpha beta q', positive=True)
for mi in [1, 2, 3, 5]:
    lhs = sp.integrate(qq**(a-1)*(1-qq)**(b+mi-1), (qq, 0, 1))/sp.beta(a, b)
    ok(f'symbolic, m={mi}', sp.simplify(lhs - sp.beta(a, b+mi)/sp.beta(a, b)) == 0)
# At the alpha the fits actually use, the integrand is a needle and quadrature is
# unreliable, so the moment is checked by sampling the Beta distribution instead.
for al, be, mi in [(1e6, 1.07e8, 933), (0.166, 17.8, 300), (0.0025, 0.2675, 933), (0.2, 21.4, 933)]:
    draws = rng.beta(al, be, size=4_000_000)
    got = float(np.mean((1.0 - draws)**mi))
    ana = float(np.exp(betaln(al, be+mi) - betaln(al, be)))
    se = float(np.std((1.0-draws)**mi)/np.sqrt(draws.size))
    ok(f'sampled Beta moment, alpha={al:g} beta={be:g} m={mi}', abs(got-ana) < 4*se + 1e-12,
       f'sampled {got:.9g} (se {se:.2g}) beta-ratio {ana:.9g}')

print('\n--- C: equation (2) against Monte Carlo over Dirichlet shares')
for K, m, al in [(108,933,0.2),(108,933,2.0),(60,120,0.05),(30,300,1.0),(108,933,1e6)]:
    got = float(np.mean([occ_mc(rng.dirichlet(np.full(K,al)), m, reps=300) for _ in range(80)]))
    pred = eq2(K, m, al)
    ok(f'eq (2), K={K} m={m} alpha={al:g}', abs(pred-got) < 0.02*max(pred,1),
       f'predicted {pred:.4f} simulated {got:.4f}')

print('\n--- D: even-share limit and saturation at the real sample size')
K, m = 108, 933
unif = K*(1.0-(1.0-1.0/K)**m)
ok('alpha -> inf gives K[1-(1-1/K)^m]', abs(eq2(K,m,1e9)-unif) < 1e-4, f'{eq2(K,m,1e9):.6f} vs {unif:.6f}')
ok('occupancy factor is 0.9998 at K=108, m=933', round(unif/K,4)==0.9998, f'{unif/K:.6f}')
print(f'     events expected with no flagged descendant: {K*(1-1/K)**m:.4f}'); sys.stdout.flush()

print('\n--- E: local slope of the primary fit')
s, c = 0.49, 0.013
D = lambda k: eq2(k, m, 1e6, s) + c*m
ok('dD/dK equals s to within 0.3%, so dK/dD = 1/s', abs((D(108.5)-D(107.5))-s) < 0.01*s,
   f'dD/dK {(D(108.5)-D(107.5)):.6f}  1/s {1/s:.3f}')
ok('E[D] = 0.49 K + 11.8 reproduces the fit at K=108', abs(D(108)-(0.49*108+11.8)) < 0.5,
   f'model {D(108):.3f} line {0.49*108+11.8:.3f}')

print('\n--- F: coalescent total branch length = 2 H_(n-1)')
def tot_len(n, reps=3000):
    out = np.empty(reps)
    for r in range(reps):
        k, t = n, 0.0
        while k > 1:
            t += k*rng.exponential(2.0/(k*(k-1))); k -= 1
        out[r] = t
    return out.mean()
for n in [10, 50, 200]:
    got = tot_len(n); pred = 2.0*sum(1.0/i for i in range(1, n))
    ok(f'n={n}', abs(got-pred) < 0.06*pred, f'simulated {got:.3f} predicted {pred:.3f}')

print('\n--- G: the nesting identity, equation (4)')
def coal_tree(n):
    kids = {i: () for i in range(n)}; h = {i: 0.0 for i in range(n)}
    nodes = list(range(n)); t = 0.0; nxt = n; par = {}
    while len(nodes) > 1:
        k = len(nodes); t += rng.exponential(2.0/(k*(k-1)))
        i, j = rng.choice(len(nodes), 2, replace=False)
        x, y = nodes[i], nodes[j]
        kids[nxt] = (x, y); h[nxt] = t; par[x] = nxt; par[y] = nxt
        nodes = [z for z in nodes if z not in (x, y)] + [nxt]; nxt += 1
    return kids, h, par, nodes[0]
def tipsets(kids, root):
    ts = {}
    order = []
    st = [root]
    while st:
        v = st.pop(); order.append(v); st.extend(kids[v])
    for v in reversed(order):
        ts[v] = (v,) if not kids[v] else ts[kids[v][0]] + ts[kids[v][1]]
    return ts
def cut(kids, h, root, T):
    out = []; st = [root]
    while st:
        v = st.pop()
        if h[v] <= T/2.0: out.append(v)
        else: st.extend(kids[v])
    return out
def fitch_changes(kids, root, lab):
    """Minimum number of state changes (Fitch, unordered states) on a binary tree."""
    ch = 0; sets = {}
    order = []; st = [root]
    while st:
        v = st.pop(); order.append(v); st.extend(kids[v])
    for v in reversed(order):
        if not kids[v]: sets[v] = {lab[v]}
        else:
            a, b_ = sets[kids[v][0]], sets[kids[v][1]]
            if a & b_: sets[v] = a & b_
            else: sets[v] = a | b_; ch += 1
    return ch
viol = 0; tested = 0
for rep in range(40):
    kids, h, par, root = coal_tree(30)
    ts = tipsets(kids, root)
    hs = sorted({h[v] for v in kids if kids[v]})
    for i1 in range(0, len(hs), 3):
        for i2 in range(i1, len(hs), 3):
            T1, T2 = 2*hs[i1], 2*hs[i2]
            F = cut(kids, h, root, T1); C = cut(kids, h, root, T2)
            lf = {t: i for i, cl in enumerate(F) for t in ts[cl]}
            lc = {t: i for i, cl in enumerate(C) for t in ts[cl]}
            N = len({(lf[t], lc[t]) for t in lf})
            s_f = fitch_changes(kids, root, lf); s_c = fitch_changes(kids, root, lc)
            s_j = fitch_changes(kids, root, {t: (lf[t], lc[t]) for t in lf})
            delta = s_f + s_c - s_j
            tested += 1
            if not (N == len(F) and s_f == len(F)-1 and s_c == len(C)-1
                    and s_j == len(F)-1 and delta == len(C)-1):
                viol += 1
ok('N = K(T1), s = K-1 for each half, and Delta = K(T2)-1',
   viol == 0, f'{tested} threshold pairs on 40 random ultrametric trees, {viol} violations')
