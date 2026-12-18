#!/usr/bin/env python3
"""ES-18 program 2 (independent of es18_fpart.py): FPART*(n) by the DUAL LP over ALL maximal type sets.
t*(S) = max z(S) s.t. z >= 0, u_a >= 0, sum_a u_a <= 1, z(A) <= u_a for every maximal type-a set A.
Independent parts: signotopes enumerated triple by triple (colex) with the 4-subset one-sign-change rule; n-gon test =
n points in convex position (no point inside a triangle of three others, chirotope test); type sets = subsets (bitmask)
containing no a-cup / b-cap found by brute-force combinations; LP by interior point (highs-ipm).
Modes:  sig Nmax n  |  bed FILE n  |  cert CERT.json  (checks a program-1 primal certificate exactly)"""
import sys, itertools, json
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog

def sgn_perm(t):
    s = 1; t = list(t)
    for i in range(len(t)):
        for j in range(i+1, len(t)):
            if t[i] > t[j]: s = -s
    return s

def X(C, a, b, c):
    return sgn_perm((a, b, c)) * C[tuple(sorted((a, b, c)))]

def convex(C, pts):
    for p in pts:
        others = [q for q in pts if q != p]
        for a, b, c in itertools.combinations(others, 3):
            o = X(C, a, b, c)
            if X(C, a, b, p) == o and X(C, b, c, p) == o and X(C, c, a, p) == o: return False
    return True

def gon_free(C, N, n):
    return not any(convex(C, S) for S in itertools.combinations(range(N), n))

def signotopes(N):
    T = sorted(itertools.combinations(range(N), 3), key=lambda t: (t[2], t[1], t[0]))   # colex
    pos = {t: i for i, t in enumerate(T)}
    quads_at = {}
    for q in itertools.combinations(range(N), 4):
        subs = list(itertools.combinations(q, 3))   # lex order of the 3-subsets
        last = max(pos[s] for s in subs); quads_at.setdefault(last, []).append(subs)
    val = {}
    def rec(i):
        if i == len(T): yield dict(val); return
        for v in (1, -1):
            val[T[i]] = v; ok = True
            for subs in quads_at.get(i, []):
                seq = [val[s] for s in subs]
                if sum(seq[k] != seq[k+1] for k in range(3)) > 1: ok = False; break
            if ok: yield from rec(i+1)
            del val[T[i]]
    yield from rec(0)

def chains(C, N, m, sg):
    out = []
    for Y in itertools.combinations(range(N), m):
        if all(C[(Y[i], Y[i+1], Y[i+2])] == sg for i in range(m-2)): out.append(sum(1 << p for p in Y))
    return out

def maximal_type_sets(C, N, n):
    full = np.arange(1 << N, dtype=np.int64); res = {}
    for a in range(2, n+1):
        b = n + 2 - a; bad = np.zeros(1 << N, dtype=bool)
        for f in chains(C, N, a, 1) + chains(C, N, b, -1):
            bad |= (full & f) == f
        good = ~bad; maxi = good.copy()
        for p in range(N):
            ext = full | (1 << p); inside = (full >> p) & 1
            maxi &= ~((inside == 0) & good[ext])
        res[a] = [int(m) for m in np.nonzero(maxi)[0]]
    return res

def tdual(C, N, n):
    ms = maximal_type_sets(C, N, n); types = list(range(2, n+1)); T = len(types)
    rows = []
    for a in types:
        for m in ms[a]:
            r = np.zeros(N + T)
            for p in range(N):
                if m >> p & 1: r[p] = 1
            r[N + a - 2] = -1; rows.append(r)
    r = np.zeros(N + T); r[N:] = 1; rows.append(r)
    b = np.zeros(len(rows)); b[-1] = 1
    obj = np.r_[-np.ones(N), np.zeros(T)]
    res = linprog(obj, A_ub=np.array(rows), b_ub=b, bounds=(0, None), method='highs-ipm')
    assert res.status == 0, res.message
    return -res.fun, sum(len(v) for v in ms.values())

def orient(p, q, r):
    v = (q[0]-p[0])*(r[1]-p[1]) - (q[1]-p[1])*(r[0]-p[0]); return (v > 0) - (v < 0)

def chi_pts(P):
    return {(i, j, k): orient(P[i], P[j], P[k]) for i, j, k in itertools.combinations(range(len(P)), 3)}

if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'sig':
        Nmax, n = int(sys.argv[2]), int(sys.argv[3])
        for N in range(3, Nmax+1):
            tot = 0; free = 0; worst = 0.0
            for C in signotopes(N):
                tot += 1
                if not gon_free(C, N, n): continue
                free += 1; t, _ = tdual(C, N, n); worst = max(worst, t)
            print(f"RESULT es18_p2_sig N={N} n={n} signotopes={tot} {n}-gon-free={free} max_t*={worst:.9f} "
                  f"FPART*={'HOLDS' if worst <= 1 + 1e-7 else 'FAILS'} min_slack={1-worst:.9f}", flush=True)
    elif mode == 'bed':
        fn, n = sys.argv[2], int(sys.argv[3])
        P = sorted((int(l.split()[0]), int(l.split()[1])) for l in open(fn) if len(l.split()) >= 2)
        C = chi_pts(P); t, nc = tdual(C, len(P), n)
        print(f"RESULT es18_p2_bed {fn.split('/')[-1]} n={n} N={len(P)} maximal_type_sets={nc} t*={t:.9f}", flush=True)
    elif mode == 'cert':
        d = json.load(open(sys.argv[2])); n = d['n']; P = sorted(tuple(p) for p in d['points']); N = len(P); C = chi_pts(P)
        cov = [F(0)]*N; Y = {}
        for a, A, y in d['cert']:
            y = F(y); assert y >= 0
            for m, sg in ((a, 1), (n + 2 - a, -1)):
                for Z in itertools.combinations(sorted(A), m):
                    assert not all(C[(Z[i], Z[i+1], Z[i+2])] == sg for i in range(m-2)), ("column not of its type", a, A)
            Y[a] = Y.get(a, F(0)) + y
            for p in A: cov[p] += y
        hi = max(Y.values()) / min(cov)
        print(f"RESULT es18_p2_cert {sys.argv[2].split('/')[-1]} columns={len(d['cert'])} all_typed=True "
              f"min_cover={min(cov)} max_type_sum={max(Y.values())} t*<={hi} FPART*={'CERTIFIED' if hi <= 1 else 'NOT'}", flush=True)
