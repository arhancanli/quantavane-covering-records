"""Referee (18 Dec 2026 evening): union-closed UC-47 checks, own code, mpmath 50 digits."""
import itertools as it, random
from collections import Counter
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 50

def H(counter, m):
    return -sum((mp.mpf(c) / m) * mp.log(mp.mpf(c) / m) for c in counter.values())

def fent(F, S):  # entropy of A n S, A uniform on list F
    return H(Counter(A & S for A in F), len(F))

def freqs(F, U):
    m = len(F); return {y: Fr(sum(1 for A in F if y in A), m) for y in U}

def chain_int(fun, q, lo, hi):  # int_lo^hi fun({y: q_y >= theta}) dtheta, q exact rationals
    lo, hi = Fr(lo), Fr(hi)
    cuts = sorted(set([lo, hi] + [v for v in q.values() if lo < v < hi]))
    tot = mp.mpf(0)
    for a, b in zip(cuts, cuts[1:]):
        th = (a + b) / 2  # set is constant on (a,b]
        S = frozenset(y for y, v in q.items() if v >= b)
        tot += (mp.mpf(b.numerator) / b.denominator - mp.mpf(a.numerator) / a.denominator) * fun(S)
    return tot

def W(F, U):
    m = len(F)
    if m <= 1: return mp.mpf(0)
    p = freqs(F, U)
    return 2 * chain_int(lambda S: fent(F, S), p, 0, 1) - mp.log(m)

def split_margin(F, U, x):
    F1 = [A - {x} for A in F if x in A]; F0 = [A for A in F if x not in A]
    m = len(F); U2 = [y for y in U if y != x]
    return W(F, U) - mp.mpf(len(F1)) / m * W(F1, U2) - mp.mpf(len(F0)) / m * W(F0, U2)

def is_uc(F):
    s = set(F); return all((A | B) in s for A in F for B in F)

def h(t): return -t * mp.log(t) - (1 - t) * mp.log(1 - t)

out = []
X = ['x1', 'x2', 'x3']; B6 = list(range(6))
top = [frozenset(X) | frozenset(set(B6) - {i}) for i in B6] + [frozenset(X) | frozenset(B6)]
U9 = X + B6
for name, chain in [("chain ∅,{x1},{x1,x2} (m=10)", [frozenset(), frozenset(['x1']), frozenset(['x1', 'x2'])]),
                    ("chain ∅,{x1},{x1,x2},X (m=11)", [frozenset(), frozenset(['x1']), frozenset(['x1', 'x2']), frozenset(X)])]:
    F = chain + top
    ms = [split_margin(F, U9, x) for x in U9]
    out.append(f"D(6,3) {name}: m={len(F)} uc={is_uc(F)} W={mp.nstr(W(F, U9), 12)} max SPLIT margin={mp.nstr(max(ms), 14)} all<0={all(v < 0 for v in ms)}")

# cones
for k in [5, 15, 18, 19, 20, 30]:
    Y = list(range(k)); U = ['x'] + Y
    F = [frozenset(), frozenset(['x'])] + [frozenset(['x']) | frozenset(S) for r in (k - 1, k) for S in it.combinations(Y, r)]
    M = k + 3
    sx = split_margin(F, U, 'x'); sy = split_margin(F, U, 0)
    cfx = (4 * h(mp.mpf(1) / M) + (k - 3) * mp.log(M) - (k - 2) * mp.log(k + 2)) / M
    cfy = (4 * h(mp.mpf(1) / M) + (k - 3) * mp.log(M) - (k - 2) * mp.log(k) - mp.log(3) + mp.mpf(4) / 3 * mp.log(2)) / M
    Ic = (2 / mp.mpf(M)) * h(mp.mpf(1) / M) + (mp.mpf(k) / M) * mp.log(M)
    Idir = (W(F, U) + mp.log(M)) / 2
    out.append(f"C({k}) m={len(F)} uc={is_uc(F)} SPLIT(x)={mp.nstr(sx,11)} cf={mp.nstr(cfx,11)} SPLIT(y)={mp.nstr(sy,11)} cf={mp.nstr(cfy,11)} I-cf={mp.nstr(Idir-Ic,5)}")

# Lemma 1 and Lemma 2 identities on random union-closed families
random.seed(7)
def rand_uc(n):
    gens = [frozenset(y for y in range(n) if random.random() < 0.45) for _ in range(random.randint(2, 5))]
    F = {frozenset()}
    for g in gens:
        F |= {A | g for A in F}
    return list(F)
e1 = e2 = mp.mpf(0); tests = 0
for trial in range(60):
    n = random.randint(3, 6); U = list(range(n)); F = rand_uc(n); m = len(F)
    p = freqs(F, U)
    xs = [x for x in U if 0 < p[x] < 1]
    if m < 3 or not xs: continue
    x = random.choice(xs); P = p[x]; Pm = mp.mpf(P.numerator) / P.denominator
    U2 = [y for y in U if y != x]
    F1 = [A - {x} for A in F if x in A]; F0 = [A for A in F if x not in A]
    q = {y: p[y] for y in U2}; q1 = freqs(F1, U2); q0 = freqs(F0, U2)
    f1L = lambda z: chain_int(lambda S: fent(F1, S), z, 0, 1)
    f0L = lambda z: chain_int(lambda S: fent(F0, S), z, 0, 1)
    g = lambda S: fent(F, S) - Pm * fent(F1, S) - (1 - Pm) * fent(F0, S)
    rhs = 2 * ((Pm - mp.mpf(1) / 2) * h(Pm) + Pm * (f1L(q) - f1L(q1)) + (1 - Pm) * (f0L(q) - f0L(q0)) + chain_int(g, q, P, 1))
    e1 = max(e1, abs(split_margin(F, U, x) - rhs))
    # Lemma 2
    Fp = list(set(A - {x} for A in F)); mp_ = len(Fp)
    pp = freqs(Fp, U2)
    gnu = lambda S: fent(F, S)  # S subset of U2: law of A-x
    gu = lambda S: fent(Fp, S)
    def HXgiven(S):  # H(X | A n S)
        return fent(F, S | {x}) - fent(F, S)
    rhs2 = 2 * (chain_int(gnu, q, 0, 1) - chain_int(gu, pp, 0, 1)) + 2 * chain_int(HXgiven, q, 0, P) - mp.log(mp.mpf(m) / mp_)
    lhs2 = W(F, U) - W(Fp, U2)
    e2 = max(e2, abs(lhs2 - rhs2)); tests += 1
out.append(f"Lemma1 identity: tests={tests} max|err|={mp.nstr(e1,3)} ; Lemma2 identity max|err|={mp.nstr(e2,3)}")
print("\n".join(out))
