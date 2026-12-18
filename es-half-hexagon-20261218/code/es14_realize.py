#!/usr/bin/env python3
"""ES-14 (18 Dec 2026): try to realise a 3-signotope (x-sorted points) by alternating LPs.
For fixed x the orientation det is linear in y, for fixed y linear in x: minimise total hinge slack, alternate.
A hit is rounded to integers and checked exactly. Usage: es14_realize.py FILE OUT.txt [starts]"""
import sys, json, random
import numpy as np
from scipy.optimize import linprog
F, OUT = sys.argv[1], sys.argv[2]; STARTS = int(sys.argv[3]) if len(sys.argv) > 3 else 60
raw = json.load(open(F)); S = {tuple(int(v) for v in k.strip('()').split(',')): int(s) for k, s in raw.items()}
N = 1 + max(max(t) for t in S); T = sorted(S)
def det(p, q, r): return (q[0]-p[0])*(r[1]-p[1]) - (q[1]-p[1])*(r[0]-p[0])
def step(x, y, sg, which):
    m = len(T); A = np.zeros((m, N + m)); b = -np.ones(m)
    for r, (i, j, k) in enumerate(T):
        s = sg * S[(i, j, k)]
        if which == 'y':
            A[r, k] += (x[j]-x[i]); A[r, i] -= (x[j]-x[i]); A[r, j] -= (x[k]-x[i]); A[r, i] += (x[k]-x[i])
        else:
            A[r, j] += (y[k]-y[i]); A[r, i] -= (y[k]-y[i]); A[r, k] -= (y[j]-y[i]); A[r, i] += (y[j]-y[i])
        A[r, :N] *= -s; A[r, N + r] = -1
    c = np.r_[np.zeros(N), np.ones(m)]
    bounds = [(-1e4, 1e4)] * N + [(0, None)] * m
    if which == 'x':
        extra = np.zeros((N-1, N + m))
        for i in range(N-1): extra[i, i] = 1; extra[i, i+1] = -1
        A = np.vstack([A, extra]); b = np.r_[b, -np.ones(N-1)]
    res = linprog(c, A_ub=A, b_ub=b, bounds=bounds, method='highs')
    if res.status != 0: return None, 1e18
    return res.x[:N], res.fun
def exact(x, y, sg):
    for sc in (10**3, 10**4, 10**5, 10**6):
        P = [(round(a*sc), round(c*sc)) for a, c in zip(x, y)]
        if any(P[i][0] >= P[i+1][0] for i in range(N-1)): continue
        if all(det(P[i], P[j], P[k]) * sg * S[(i, j, k)] > 0 for (i, j, k) in T): return P, sg
    return None
random.seed(14); best = 1e18
for st in range(STARTS):
    for sg in (1, -1):
        if st == 0: x = list(range(N))
        elif st % 3 == 1: x = sorted(random.uniform(0, 100) for _ in range(N))
        elif st % 3 == 2: x = [i*i + random.random() for i in range(N)]
        else: x = sorted(random.gauss(0, 30) for _ in range(N))
        y = None
        for it in range(25):
            y2, f = step(x, y, sg, 'y')
            if y2 is None: break
            y = y2; best = min(best, f)
            if f < 1e-7:
                r = exact(x, y, sg)
                if r:
                    P, s0 = r
                    open(OUT, 'w').write(''.join(f"{i} {p[0]} {p[1]}\n" for i, p in enumerate(P)))
                    print("REALISED start", st, "sign", s0, "iter", it, "->", OUT); sys.exit(0)
            x2, f = step(x, y, sg, 'x')
            if x2 is None: break
            x = x2; best = min(best, f)
print("NOT REALISED after", STARTS, "starts; best total slack", best)
