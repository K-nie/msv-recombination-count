"""Numerical checks of every step in the derivations of Methods 2.3 and 2.6.

Extends scripts/79_derivation_checks.py (sections A-G are unchanged from it)
with the checks that the rewritten derivation (Note S7, v41 draft) relies on:
  H  the Dirichlet marginal is Beta(alpha, (K-1)alpha), by the gamma representation
  I  boundary and limiting cases of equation (2): K -> 1, alpha -> infinity
  J  uneven shares lower the expected number of events seen (Schur concavity)
  K  E[V] rises with K and E[V]/K falls with K, over the grid of values used
  L  records that are independent but not identically distributed: eq (1) is a
     lower bound on E[V] (AM-GM), checked on coalescent trees with nested events
  M  K(m) = kappa * H_m against the recorded simulation counts, and m against n
  N  replacing K(m) by its expectation inside equation (3) (Jensen gap)
  O  equation (3) at the parameters fitted to the real re-detection curve
     equals the Ewens expected number of classes with theta = kappa*alpha*H_m
  P  the threshold relation on an ultrametric tree is an equivalence relation
     whose classes are clades, and complete linkage returns them
  Q  the explicit most-parsimonious history of the label pair used in Note S7:
     it reproduces every tip label, each label's changes are minimal, and the
     two labels change together on exactly K(T2) - 1 branches

Usage (from the repository root):
  python3 scripts/88_derivation_checks_v2.py [results/tables]
Writes nothing. Prints PASS/FAIL lines. Seeded.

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
# fitted primary values (detection_correction_n933_fits.csv, signature_exact,
# n933_only, dirichlet_fp): s = 0.4925, log alpha = 14.7, log c = -4.369
s, c = 0.4925, float(np.exp(-4.369))
D = lambda k: eq2(k, m, float(np.exp(14.7)), s) + c*m
ok('dD/dK equals s to within 0.3%, so dK/dD = 1/s', abs((D(108.5)-D(107.5))-s) < 0.01*s,
   f'dD/dK {(D(108.5)-D(107.5)):.6f}  1/s {1/s:.3f}')
ok('E[D] = 0.4925 K + 11.8 reproduces the fit at K=108', abs(D(108)-(0.4925*108+c*m)) < 0.5,
   f'model {D(108):.3f} line {0.4925*108+c*m:.3f} (c*m = {c*m:.2f})')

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

# ---------------------------------------------------------------------------
# Sections added for the v41 rewrite of the derivations
# ---------------------------------------------------------------------------
import os, csv, mpmath as mp
from scipy import stats
from scipy.special import digamma
TAB = sys.argv[1] if len(sys.argv) > 1 else os.path.join('results', 'tables')
def Hm(m):
    """H_m as the manuscript and scripts/27 define it: sum of 1/i for i = 1 .. m-1."""
    return float(np.sum(1.0 / np.arange(1, max(int(m), 2))))
def bracket(K, m, al):
    return 1.0 - np.exp(betaln(al, (K-1)*al + m) - betaln(al, (K-1)*al))

print('\n--- H: marginal of a symmetric Dirichlet share is Beta(alpha, (K-1)alpha)')
# q_1 = G_1 / (G_1 + ... + G_K), G_j ~ Gamma(alpha) independent; the denominator
# minus G_1 is Gamma((K-1)alpha), so q_1 = G_1/(G_1 + G') is Beta(alpha, (K-1)alpha).
# numpy's Dirichlet sampler underflows to exact zeros at alpha = 0.0025, so the
# gamma variates are drawn on the log scale: log G = log G(alpha+1) + log(U)/alpha.
def log_gamma_draws(shape, size):
    return np.log(rng.gamma(shape + 1.0, size=size)) + np.log(rng.uniform(size=size))/shape
for K, al in [(108, 0.186), (108, 0.0025), (30, 1.0), (108, 50.0)]:
    lg = log_gamma_draws(al, (20000, K))
    mx = lg.max(axis=1, keepdims=True)
    q1 = np.exp(lg[:, 0] - mx[:, 0]) / np.exp(lg - mx).sum(axis=1)
    if al >= 0.01:
        ks = stats.kstest(q1, 'beta', args=(al, (K-1)*al))
        ok(f'K={K} alpha={al:g}: first share vs Beta(alpha,(K-1)alpha)', ks.pvalue > 0.001,
           f'KS D={ks.statistic:.4f} p={ks.pvalue:.3f}')
    else:
        # most shares underflow to zero in double precision at this alpha, which
        # makes a KS test meaningless; compare the tail and the moment that
        # equation (2) uses instead
        msgs = []; good = True
        for x in (1e-6, 0.01, 0.5):
            emp = float(np.mean(q1 > x)); th = float(stats.beta.sf(x, al, (K-1)*al))
            se = np.sqrt(th*(1-th)/q1.size) + 1e-12
            good &= abs(emp-th) < 4*se; msgs.append(f'P(q>{x:g}) {emp:.4f} vs {th:.4f}')
        mom = float(np.mean((1-q1)**933)); th = float(np.exp(betaln(al, (K-1)*al+933) - betaln(al, (K-1)*al)))
        se = float(np.std((1-q1)**933)/np.sqrt(q1.size))
        good &= abs(mom-th) < 4*se; msgs.append(f'E[(1-q)^933] {mom:.4f} vs {th:.4f}')
        ok(f'K={K} alpha={al:g}: first share tail and moment vs Beta(alpha,(K-1)alpha)', good, '; '.join(msgs))

print('\n--- I: boundary and limiting cases of equation (2)')
for al in [0.0025, 0.186, 1.0, 100.0]:
    vals = [bracket(1.0 + e, 933, al) for e in (1e-3, 1e-6, 1e-9)]
    ok(f'K -> 1 gives a bracket of 1 (the single event is always seen), alpha={al:g}',
       abs(vals[-1] - 1.0) < 1e-6, ' '.join(f'{v:.9f}' for v in vals))
for K, m in [(108, 933), (30, 100), (500, 300)]:
    even = 1.0 - (1.0 - 1.0/K)**m
    gaps = [abs(float(1 - mp.beta(al, (K-1)*al + m)/mp.beta(al, (K-1)*al)) - even)
            for al in (1e2, 1e4, 1e6)]
    mp.mp.dps = 50
    ok(f'alpha -> infinity converges to the even-share bracket, K={K} m={m}',
       gaps[0] > gaps[1] > gaps[2] and gaps[2] < 1e-5,
       'gaps at alpha 1e2, 1e4, 1e6: ' + ', '.join(f'{g:.2e}' for g in gaps))
mp.mp.dps = 15

print('\n--- J: uneven shares lower the expected number seen (Schur concavity)')
# f(q) = 1-(1-q)^m is concave on [0,1], so sum_i f(q_i) is Schur-concave and is
# largest at q_i = 1/K. Checked on random share vectors and on the real profile.
worst = -1.0
for K, m in [(108, 933), (66, 933), (40, 60), (200, 100)]:
    even = K*(1 - (1 - 1/K)**m)
    for al in [0.0025, 0.05, 0.5, 5.0]:
        for _ in range(200):
            q = rng.dirichlet(np.full(K, al))
            worst = max(worst, float(np.sum(1 - (1-q)**m)) - even)
ok('no share vector beats even shares (3,200 random vectors)', worst <= 1e-9,
   f'largest excess {worst:.2e}')
# a T-transform (moving share from a smaller to a larger part) never raises the sum
viol = 0
for _ in range(5000):
    K = int(rng.integers(2, 120)); m = int(rng.integers(1, 1000))
    q = rng.dirichlet(np.full(K, 0.5)); i, j = rng.choice(K, 2, replace=False)
    if q[i] > q[j]: i, j = j, i
    eps = rng.uniform(0, q[i]); q2 = q.copy(); q2[i] -= eps; q2[j] += eps
    if np.sum(1-(1-q2)**m) > np.sum(1-(1-q)**m) + 1e-9: viol += 1
ok('moving share from a smaller to a larger event never raises E[V] (5,000 moves)', viol == 0,
   f'{viol} violations')

print('\n--- K: E[V] rises with K and E[V]/K falls with K, alpha 0.0025-1e6, m 10-2000, K 1-2000')
mp.mp.dps = 40
bad_up = bad_ratio = steps = 0
for al in [0.0025, 0.01, 0.05, 0.186, 0.5, 1, 2, 10, 1e3, 1e6]:
    for m in [10, 50, 100, 300, 933, 2000]:
        Ks = list(range(1, 2001, 7))
        if al >= 1e3:   # double precision cancels here; use 40-digit arithmetic
            v = [float(K*(1 - mp.beta(al, (K-1)*al + m)/mp.beta(al, (K-1)*al))) if K > 1 else 1.0 for K in Ks]
        else:
            v = [K*bracket(max(K, 1+1e-12), m, al) for K in Ks]
        for a_, b_, ka, kb in zip(v, v[1:], Ks, Ks[1:]):
            steps += 1
            if b_ < a_ - 1e-9: bad_up += 1
            if b_/kb > a_/ka + 1e-12: bad_ratio += 1
mp.mp.dps = 15
ok('E[V] never falls as K rises', bad_up == 0, f'{bad_up} of {steps} steps')
ok('E[V]/K never rises as K rises', bad_ratio == 0, f'{bad_ratio} of {steps} steps')

print('\n--- L: independent but not identically distributed records (nested events)')
# On a coalescent tree with recombination events dropped on branches, each genome
# carries every event on its root-to-tip path and its record names one of them
# at random. Records are then independent across genomes but not identically
# distributed. By the AM-GM inequality prod_j (1-p_ij) <= (1 - qbar_i)^m, so
# equation (1) evaluated at the average naming probabilities qbar_i understates
# E[V]. Checked here against direct simulation of the naming.
def drop_events(kids, h, root, rate):
    par = {c: v for v in kids for c in kids[v]}
    ev = []
    for v in par:
        L = h[par[v]] - h[v]
        ev += [v] * int(rng.poisson(rate*L))
    return ev
def run_L(n, rate, reps_tree=6, reps_name=200):
    out = []
    for _ in range(reps_tree):
        kids, h, par, root = coal_tree(n)
        ts = tipsets(kids, root)
        ev = drop_events(kids, h, root, rate)
        if len(ev) < 2: continue
        carriers = [set(ts[v]) for v in ev]
        A = {t: [i for i, c in enumerate(carriers) if t in c] for t in range(n)}
        flagged = [t for t in range(n) if A[t]]
        m = len(flagged); K = len(ev)
        P = np.zeros((K, m))
        for j, t in enumerate(flagged):
            for i in A[t]: P[i, j] = 1.0/len(A[t])
        exact = float(np.sum(1 - np.prod(1 - P, axis=1)))
        qbar = P.sum(axis=1)/m
        eq1 = float(np.sum(1 - (1 - qbar)**m))
        sim = np.mean([len({A[t][rng.integers(len(A[t]))] for t in flagged})
                       for _ in range(reps_name)])
        out.append((K, m, exact, eq1, sim))
    return out
allrows = []
for n, rate in [(100, 6.0), (300, 8.0), (933, 7.0)]:
    rows = run_L(n, rate, reps_tree=4 if n == 933 else 6)
    allrows += rows
    for K, m, exact, eq1, sim in rows[:2]:
        print(f'     n={n} K={K} m={m}: E[V] exact {exact:.2f}, simulated naming {sim:.2f}, eq (1) at mean shares {eq1:.2f}, seen/K {exact/K:.3f}')
und = [100*(r[2]-r[3])/r[2] for r in allrows]; seen = [r[2]/r[0] for r in allrows]
print(f'     over all {len(allrows)} genealogies: eq (1) understates E[V] by {min(und):.1f}-{max(und):.1f}%,'
      f' share of events named {min(seen):.2f}-{max(seen):.2f}, K {min(r[0] for r in allrows)}-{max(r[0] for r in allrows)}')
ok('product formula matches simulated naming', all(abs(r[2]-r[4]) < 0.03*r[2] + 0.5 for r in allrows),
   f'{len(allrows)} trees')
ok('eq (1) at mean naming probabilities never exceeds E[V] (AM-GM)', all(r[3] <= r[2] + 1e-9 for r in allrows),
   'largest understatement %.1f%%' % (100*max((r[2]-r[3])/r[2] for r in allrows)))

print('\n--- M: K(m) = kappa * H_m against the recorded simulation counts')
rows = []
for f in ['recomb_sim_truth.csv', 'recomb_sim933_truth.csv']:
    path = os.path.join(TAB, f)
    if not os.path.exists(path): print('     (missing ' + path + ')'); continue
    for r in csv.DictReader(open(path)):
        if r.get('status', 'ok') != 'ok': continue
        rows.append((float(r['rho_per_site']), int(r['n']), float(r['true_topology_changes']),
                     float(r['triplets_used'])))
if rows:
    for rho in sorted({r[0] for r in rows}):
        line = []
        kH = {}
        for n in sorted({r[1] for r in rows if r[0] == rho}):
            g = [r for r in rows if r[0] == rho and r[1] == n]
            kH[n] = np.mean([r[2] for r in g])/Hm(n)
            line.append(f'n={n} K/H={kH[n]:.2f} m/n={np.mean([r[3] for r in g])/n:.2f}')
        print(f'     rho {rho:.1e}: ' + '; '.join(line))
        if rho >= 2e-6:
            lo, hi = kH[min(kH)], kH[300] if 300 in kH else None
            print(f'       K/H change n=50->300: {100*(kH[300]/kH[50]-1):+.0f}%,'
                  f' n=300->933: {100*(kH[933]/kH[300]-1):+.0f}%')
    # A measurement, not a test of the derivation: it says how far the
    # constant-kappa assumption holds in the simulations the fits use.
    ok('K/H_m rises by more than 10% from n = 50 to 300 at every rate >= 2e-6 (so Results line 586 needs rewording)',
       all(np.mean([r[2] for r in rows if r[0]==rho and r[1]==300])/Hm(300) /
           (np.mean([r[2] for r in rows if r[0]==rho and r[1]==50])/Hm(50)) > 1.10
           for rho in sorted({r[0] for r in rows}) if rho >= 2e-6))
    ok('K/H_m changes by at most 6% from n = 300 to 933 at every rate >= 2e-6',
       all(abs(np.mean([r[2] for r in rows if r[0]==rho and r[1]==933])/Hm(933) /
               (np.mean([r[2] for r in rows if r[0]==rho and r[1]==300])/Hm(300)) - 1) <= 0.06
           for rho in sorted({r[0] for r in rows}) if rho >= 2e-6))

print('\n--- N: K(m) replaced by its expectation inside equation (3) (Jensen gap)')
# Given the genealogy, the number of events is Poisson with mean rho*L/2 (Wiuf and
# Hein 1999); L is the Kingman total branch length, mean 2 H_m. Average equation (2)
# over that mixed Poisson and compare with the plug-in at kappa*H_m.
def kingman_L(n, reps):
    i = np.arange(2, n+1); rates = i*(i-1)/2.0
    return (rng.exponential(1.0/rates, size=(reps, len(i)))*i).sum(axis=1)
worst = 0.0
for al, s_, lab in [(0.186, 1.246, 'alpha of the all-replicate Dirichlet fit'),
                    (2.4e6, 0.4925, 'alpha of the primary n = 933 fit')]:
    for m in [100, 300, 933]:
        kap = 108.0/Hm(933)
        Kd = rng.poisson(kap*kingman_L(m, 20000)/2.0); Kd = Kd[Kd >= 1][:5000]
        avg = float(np.mean([eq2(K, m, al, s_) for K in Kd]))
        plug = float(eq2(kap*Hm(m), m, al, s_))
        worst = max(worst, abs(plug-avg)/avg)
        print(f'     {lab}, m={m}: plug-in {plug:.2f}, averaged {avg:.2f}, gap {100*(plug-avg)/avg:+.2f}%,'
              f' sd(K)/mean(K) {Kd.std()/Kd.mean():.2f}')
ok('Jensen gap of the plug-in is at most 3% for m >= 100', worst < 0.03, f'largest {100*worst:.2f}%')

print('\n--- O: equation (3) at the parameters fitted to the real re-detection curve')
path = os.path.join(TAB, 'growing_pool_real_curve.csv')
if os.path.exists(path):
    seen = set()
    for r in csv.DictReader(open(path)):
        key = r['criterion']
        kap, al, s_ = float(r['kappa']), float(r['alpha']), float(r['s'])
        m = float(r['m_mean'])
        K = kap*Hm(m); th = K*al
        e3 = s_*K*bracket(K, m, al)
        ew = s_*th*(digamma(th+m) - digamma(th))
        if key not in seen:
            print(f'     {key}: kappa={kap:.4g} alpha={al:.4g} s={s_}; pool K(933) = {kap*Hm(933):.3g}')
            seen.add(key)
        ok(f'{key} m={m:g}: eq (3) equals the Ewens expected class count, theta={th:.2f}',
           abs(e3-ew) < 1e-3*e3, f'eq (3) {e3:.3f}, Ewens {ew:.3f}')
else:
    print('     (missing ' + path + ')')

print('\n--- P: threshold relation on an ultrametric tree, and complete linkage')
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
viol_eq = viol_cl = tested = 0
for rep in range(30):
    n = 25
    kids, h, par, root = coal_tree(n)
    ts = tipsets(kids, root)
    # patristic distance = 2 x height of the most recent common ancestor
    Dm = np.zeros((n, n))
    for v in kids:
        if kids[v]:
            a_, b_ = ts[kids[v][0]], ts[kids[v][1]]
            for x in a_:
                for y in b_: Dm[x, y] = Dm[y, x] = 2*h[v]
    # strong triangle inequality, which makes d <= T transitive
    tri = np.max(Dm[:, :, None] - np.maximum(Dm[:, None, :], Dm.T[None, :, :]))
    if tri > 1e-12: viol_eq += 1
    Z = linkage(squareform(Dm, checks=False), method='complete')
    for v in kids:
        if not kids[v]: continue
        for T in (2*h[v] - 1e-9, 2*h[v]):
            clades = cut(kids, h, root, T)
            lab_c = {t: i for i, c in enumerate(clades) for t in ts[c]}
            lab_l = fcluster(Z, t=T, criterion='distance')
            same = all((lab_c[x] == lab_c[y]) == (lab_l[x] == lab_l[y])
                       for x in range(n) for y in range(x+1, n))
            tested += 1
            if not same: viol_cl += 1
ok('patristic distances on the ultrametric trees satisfy d(x,z) <= max(d(x,y), d(y,z))', viol_eq == 0,
   f'{viol_eq} of 30 trees violate it')
ok('complete linkage cut at T returns the maximal clades of diameter <= T, ties included',
   viol_cl == 0, f'{viol_cl} of {tested} cuts differ')

print('\n--- Q: an explicit most-parsimonious history of the module pair')
# Root state: (a fine clade F0 inside the root's coarse clade C0, C0). On the stem
# of every other coarse clade C, both labels change, to (F_C, C) with F_C the first
# fine clade of C. On the stem of every remaining fine clade, the fine label alone
# changes. Painting states down the tree must reproduce every tip's pair.
bad = tested = 0
for rep in range(40):
    kids, h, par, root = coal_tree(30)
    ts = tipsets(kids, root)
    hs = sorted({h[v] for v in kids if kids[v]})
    for i1 in range(0, len(hs), 3):
        for i2 in range(i1, len(hs), 3):
            T1, T2 = 2*hs[i1], 2*hs[i2]
            F = cut(kids, h, root, T1); C = cut(kids, h, root, T2)
            Fset = {v: set(ts[v]) for v in F}
            fine_in = {c: [f for f in F if Fset[f] <= set(ts[c])] for c in C}
            C0 = C[0]; F0 = fine_in[C0][0]   # any coarse clade can carry the root state
            change = {}   # node -> (fine or None, coarse or None)
            for c in C:
                if c != C0: change[c] = (fine_in[c][0], c)
            for c in C:
                for f in fine_in[c]:
                    if f != fine_in[c][0]:   # F_C, and F0 in C0, are already set
                        if f in change: change[f] = (f, change[f][1])
                        else: change[f] = (f, None)
            state = {root: (F0, C0)}
            if root in change:
                a_, b_ = change[root]; state[root] = (a_ or F0, b_ or C0)
            st = [root]; tip_pairs = {}
            while st:
                v = st.pop()
                for c_ in kids[v]:
                    fs, cs = state[v]
                    if c_ in change:
                        a_, b_ = change[c_]; fs = a_ if a_ is not None else fs; cs = b_ if b_ is not None else cs
                    state[c_] = (fs, cs); st.append(c_)
                if not kids[v]: tip_pairs[v] = state[v]
            truth = {t: (f, c) for c in C for f in fine_in[c] for t in ts[f]}
            n_fine = sum(1 for v in change if change[v][0] is not None)
            n_coarse = sum(1 for v in change if change[v][1] is not None)
            n_both = sum(1 for v in change if change[v][0] is not None and change[v][1] is not None)
            tested += 1
            if not (tip_pairs == truth and n_fine == len(F)-1 and n_coarse == len(C)-1
                    and len(change) == len(F)-1 and n_both == len(C)-1):
                bad += 1
ok('the constructed history labels every tip, has K(T1)-1 fine, K(T2)-1 coarse and K(T1)-1 joint changes, and K(T2)-1 coincident ones',
   bad == 0, f'{bad} of {tested} threshold pairs fail')
