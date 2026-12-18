#!/usr/bin/env python3
"""ES-14 HALF CEGAR (18 Dec 2026): search ALL n-gon-free 3-signotopes on N elements for a counterexample to HALF(n)
(no (n-1)-gon-free subset of size ceil(N/2)).  Outer: signotope + no n-gon + for each stored subset T: T contains an
(n-1)-gon (Tseitin: OR over (n-1)-subsets Q of T and cup/cap splits of Q).  Inner: SAT + cardinality on the model.
Outer UNSAT => HALF(n) holds for every n-gon-free signotope on N elements.  Usage: es14_half_cegar.py N n [maxit]"""
import sys, itertools, time
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
N, n = int(sys.argv[1]), int(sys.argv[2]); MAXIT = int(sys.argv[3]) if len(sys.argv) > 3 else 10**9
k = n - 1; need = (N + 1) // 2; t0 = time.time()
tri = {t: i+1 for i, t in enumerate(itertools.combinations(range(N), 3))}; top = len(tri)
def T3(a, b, c): return tri[(a, b, c)]
def splits(X):   # (lower cup literal list, upper cap literal list) for every interior split
    mid = X[1:-1]
    for m in range(1 << len(mid)):
        lo = [X[0]] + [mid[i] for i in range(len(mid)) if m >> i & 1] + [X[-1]]
        up = [X[0]] + [mid[i] for i in range(len(mid)) if not m >> i & 1] + [X[-1]]
        yield [T3(*lo[t:t+3]) for t in range(len(lo)-2)] + [-T3(*up[t:t+3]) for t in range(len(up)-2)]
cl = []
for q in itertools.combinations(range(N), 4):
    ts = [tri[c] for c in itertools.combinations(q, 3)]
    for p, r, s in itertools.combinations(range(4), 3): cl.append([-ts[p], ts[r], -ts[s]]); cl.append([ts[p], -ts[r], ts[s]])
for X in itertools.combinations(range(N), n):
    for lits in splits(X): cl.append([-l for l in lits])
print(f"START half_cegar N={N} n={n} need={need} clauses={len(cl)}", flush=True)
outer = Solver(name='cd15', bootstrap_with=cl)
def convex(sig, X):
    return any(all(sig[abs(l)] == (1 if l > 0 else -1) for l in lits) for lits in splits(X))
it = 0
while it < MAXIT:
    it += 1
    if not outer.solve():
        print(f"RESULT half_cegar N={N} n={n} OUTER_UNSAT iterations={it} time={time.time()-t0:.0f}s => HALF({n}) holds for every {n}-gon-free signotope on {N} elements", flush=True); break
    m = outer.get_model(); sig = {abs(l): (1 if l > 0 else -1) for l in m if abs(l) <= len(tri)}
    G = [X for X in itertools.combinations(range(N), k) if convex(sig, X)]
    card = CardEnc.atleast(lits=list(range(1, N+1)), bound=need, top_id=N, encoding=EncType.seqcounter)
    with Solver(name='cd15', bootstrap_with=[[-(p+1) for p in X] for X in G] + card.clauses) as I:
        if not I.solve():
            print(f"RESULT half_cegar N={N} n={n} COUNTEREXAMPLE iteration={it} sig={''.join('+' if sig[i] > 0 else '-' for i in range(1, len(tri)+1))}", flush=True); break
        Tset = [p for p in range(N) if I.get_model()[p] > 0]
    # block: T contains a k-gon
    global_aux = []
    for Q in itertools.combinations(Tset, k):
        for lits in splits(Q):
            top += 1; global_aux.append(top)
            for l in lits: outer.add_clause([-top, l])
    outer.add_clause(global_aux)
    if it % 200 == 0: print(f"it {it} |T|={len(Tset)} time {time.time()-t0:.0f}s", flush=True)
else:
    print(f"RESULT half_cegar N={N} n={n} CAP iterations={it}", flush=True)
