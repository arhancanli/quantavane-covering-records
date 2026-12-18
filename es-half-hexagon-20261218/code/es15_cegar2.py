#!/usr/bin/env python3
"""ES-15 PROGRAM 2 (18 Dec 2026), written from the definitions, independent of es13/es14 code.
Convexity: chirotope chi (sign of permutation x sorted-triple sign); d inside triangle abc iff chi(abd)=chi(bcd)=chi(cad)=chi(abc);
a set is convex iff no 4-subset has a point inside the triangle of the other three (Caratheodory; NOT the cup/cap split).
Signotope axiom: for a<b<c<d the sign sequence of (abc,abd,acd,bcd) changes sign at most once (forbidden patterns listed).
Outer SAT (Glucose4): signotope + no n-gon (every n-subset has a non-convex 4-subset) + refinements; inner: numpy enumeration.
Modes: half   : is there a subset of size need=ceil(N/2) with no (n-1)-gon?  (HALF(n))
       split2 : 2-colouring with no monochromatic (n-1)-gon? (SPLIT2(n))
       quad   : colouring with C=2^(n-4) colours, no monochromatic convex 4-set (QUAD(n), INVENT ES-15)
Outer UNSAT => statement holds for EVERY n-gon-free signotope on N elements.
Usage: es15_cegar2.py N n mode [K=32] [need_override] [--red-nogon]"""
import sys, itertools, time, random
import numpy as np
from pysat.solvers import Solver
args = [a for a in sys.argv[1:] if not a.startswith('--')]; RED_NOGON = '--red-nogon' in sys.argv
N, n, mode = int(args[0]), int(args[1]), args[2]; K = int(args[3]) if len(args) > 3 else 32
need = int(args[4]) if len(args) > 4 else (N + 1) // 2; m = n - 1; C = 2 ** (n - 4); t0 = time.time(); random.seed(15)
trip = list(itertools.combinations(range(N), 3)); tv = {t: i + 1 for i, t in enumerate(trip)}; top = len(trip)
def chi(s, i, j, k):
    a = [i, j, k]; sg = 1
    for x in range(3):
        for y in range(2 - x):
            if a[y] > a[y + 1]: a[y], a[y + 1] = a[y + 1], a[y]; sg = -sg
    return sg * s[tuple(a)]
def inside(s, d, a, b, c):
    o = chi(s, a, b, c); return chi(s, a, b, d) == o and chi(s, b, c, d) == o and chi(s, c, a, d) == o
def conv4(s, Q):
    return not any(inside(s, Q[i], *[Q[j] for j in range(4) if j != i]) for i in range(4))
# truth table of conv4 on the 16 sign patterns of (abc,abd,acd,bcd) for Q=(0,1,2,3)
TT = {}
for bits in itertools.product((1, -1), repeat=4):
    s = dict(zip(itertools.combinations(range(4), 3), bits)); TT[bits] = conv4(s, (0, 1, 2, 3))
def changes(b): return sum(b[i] != b[i + 1] for i in range(3))
quads = list(itertools.combinations(range(N), 4)); qv = {}
cl = []
for Q in quads:
    top += 1; qv[Q] = top; ts = [tv[t] for t in itertools.combinations(Q, 3)]
    for bits in itertools.product((1, -1), repeat=4):
        neg = [-ts[i] if bits[i] > 0 else ts[i] for i in range(4)]     # clause falsified exactly by this pattern
        if changes(bits) >= 2: cl.append(neg)
        else: cl.append(neg + ([qv[Q]] if TT[bits] else [-qv[Q]]))
if not RED_NOGON:
    for X in itertools.combinations(range(N), n): cl.append([-qv[Q] for Q in itertools.combinations(X, 4)])
gv = {}
if m >= 5:
    for X in itertools.combinations(range(N), m):
        top += 1; gv[X] = top
        for Q in itertools.combinations(X, 4): cl.append([-top, qv[Q]])
else:
    for Q in quads: gv[Q] = qv[Q]
print(f"START es15_cegar2 mode={mode} N={N} n={n} need={need} C={C} K={K} red_nogon={RED_NOGON} vars={top} clauses={len(cl)}", flush=True)
S = Solver(name='g4', bootstrap_with=cl)
if mode == "es":
    r = S.solve(); print(f"RESULT es15_cegar2 mode=es N={N} n={n} outer={'SAT' if r else 'UNSAT'} valid_patterns={sum(1 for b in TT if changes(b) < 2)} convex_valid={sum(1 for b in TT if changes(b) < 2 and TT[b])} time={time.time()-t0:.0f}s", flush=True); raise SystemExit
def gonmasks(s, k):
    c4 = {Q: conv4(s, Q) for Q in quads}
    return [sum(1 << p for p in X) for X in itertools.combinations(range(N), k) if all(c4[Q] for Q in itertools.combinations(X, 4))]
def subsets_of(mask, k): return list(itertools.combinations([p for p in range(N) if mask >> p & 1], k))
if mode == 'half':
    SUB = np.array([sum(1 << p for p in T) for T in itertools.combinations(range(N), need)], dtype=np.int64)
if mode == 'split2':
    COL = np.arange(1 << (N - 1), dtype=np.int64)
it = 0; added = 0
FAM = []
while True:
    it += 1
    if not S.solve():
        if mode == "half":
            import json; json.dump({"N": N, "n": n, "need": need, "T": FAM}, open(f"half_fam_N{N}_n{n}.json", "w"))
        print(f"RESULT es15_cegar2 mode={mode} N={N} n={n} OUTER_UNSAT iterations={it} refinements={added} time={time.time()-t0:.0f}s", flush=True); break
    md = S.get_model(); s = {t: (1 if md[tv[t] - 1] > 0 else -1) for t in trip}
    if it % 25 == 1 and not RED_NOGON: assert not gonmasks(s, n), "outer model has an n-gon"
    G = np.array(gonmasks(s, m), dtype=np.int64); new = []
    if mode == 'half':
        free = np.ones(len(SUB), bool) if len(G) == 0 else ~((SUB[:, None] & G[None, :]) == G[None, :]).any(1)
        idx = np.nonzero(free)[0]
        for i in random.sample(list(idx), min(K, len(idx))): new.append([gv[X] for X in subsets_of(int(SUB[i]), m)]); FAM.append([p for p in range(N) if int(SUB[i]) >> p & 1])
    elif mode == 'split2':
        A = COL; B = ((1 << N) - 1) ^ COL
        if len(G) == 0: ok = np.ones(len(COL), bool)
        else: ok = ~(((A[:, None] & G[None, :]) == G[None, :]) | ((B[:, None] & G[None, :]) == G[None, :])).any(1)
        idx = np.nonzero(ok)[0]
        for i in random.sample(list(idx), min(K, len(idx))):
            a = int(COL[i]); b = ((1 << N) - 1) ^ a
            new.append([gv[X] for X in subsets_of(a, m)] + [gv[X] for X in subsets_of(b, m)])
    else:   # quad: C-colourings with no monochromatic convex 4-set, by SAT, up to K
        Gl = [g for g in G.tolist()]; cv = lambda p, c: p * C + c + 1; ccl = []
        for p in range(N): ccl.append([cv(p, c) for c in range(C)])
        for g in Gl:
            P = [p for p in range(N) if g >> p & 1]
            for c in range(C): ccl.append([-cv(p, c) for p in P])
        ccl.append([cv(N - 1, 0)])
        with Solver(name='m22', bootstrap_with=ccl) as I:
            while len(new) < K and I.solve():
                mm = I.get_model(); col = [next(c for c in range(C) if mm[cv(p, c) - 1] > 0) for p in range(N)]
                lits = [qv[Q] for Q in quads if len({col[q] for q in Q}) == 1]
                new.append(lits); I.add_clause([-cv(p, col[p]) for p in range(N)])
    if not new:
        sigstr = ''.join('+' if s[t] > 0 else '-' for t in trip)
        print(f"RESULT es15_cegar2 mode={mode} N={N} n={n} COUNTEREXAMPLE iteration={it} sig={sigstr}", flush=True); break
    for c in new:
        if not c: raise SystemExit("empty refinement clause (bug)")
        S.add_clause(c); added += 1
    if it % 200 == 0: print(f"it {it} refinements {added} time {time.time()-t0:.0f}s", flush=True)
