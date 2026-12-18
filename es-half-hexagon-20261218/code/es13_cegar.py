#!/usr/bin/env python3
"""ES-13 CEGAR (18 Dec 2026): try to PROVE PART*(n) for ALL n-gon-free 3-signotopes on N elements (fixed order = every
direction of every realisable set, plus non-realisable ones), or find a signotope where it fails.
Outer SAT: signotope axioms (Felsner-Weil: on each 4-set the 4 triple signs in lex order change sign at most once)
          + no convex n-gon (n-subset, interior split into lower cup / upper cap: forbid every split)
          + one blocking clause per partition found: "partition pi is INVALID" (some class contains a forbidden chain).
Inner SAT: given sigma, PART(n) over class variables.  Inner UNSAT => sigma is a counterexample (printed, saved).
Outer UNSAT => PART*(n) holds for every n-gon-free signotope on N elements; final CNF dumped for kissat + drat-trim.
Usage: es13_cegar.py N n OUTDIR [max_iters]
"""
import sys, itertools, json, os, time
from pysat.solvers import Solver
N, n, OUT = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
MAXIT = int(sys.argv[4]) if len(sys.argv) > 4 else 10**9
os.makedirs(OUT, exist_ok=True)
tri = {t: i+1 for i, t in enumerate(itertools.combinations(range(N), 3))}
nv = len(tri); clauses = []
def T(i, j, k): return tri[(i, j, k)]
for q in itertools.combinations(range(N), 4):
    ts = [T(*c) for c in itertools.combinations(q, 3)]           # lex order
    for p, r, s_ in itertools.combinations(range(4), 3):
        a, b, c = ts[p], ts[r], ts[s_]
        clauses.append([-a, b, -c]); clauses.append([a, -b, c])
def chain_lits(seq, sign):   # seq sorted; consecutive triples all of the sign
    return [sign*T(seq[t], seq[t+1], seq[t+2]) for t in range(len(seq)-2)]
ngon = 0
RED = os.environ.get("RED_NOGON") == "1"
for S in ([] if RED else itertools.combinations(range(N), n)):
    first, last, mid = S[0], S[-1], S[1:-1]
    for mask in range(1 << len(mid)):
        low = [m for b, m in enumerate(mid) if mask >> b & 1]; up = [m for b, m in enumerate(mid) if not mask >> b & 1]
        lits = chain_lits([first]+low+[last], +1) + chain_lits([first]+up+[last], -1)
        clauses.append([-l for l in lits]); ngon += 1
outer = Solver(name='cadical195', bootstrap_with=clauses)
base = len(clauses)
def chains_sigma(sig, idx, L, sign):
    res = []
    def rec(ch):
        if len(ch) == L: res.append(tuple(ch)); return
        for nx in idx:
            if nx <= ch[-1]: continue
            if len(ch) >= 2 and sig[T(ch[-2], ch[-1], nx)] != sign: continue
            rec(ch+[nx])
    for s in idx: rec([s])
    return res
def inner(sig):
    var = lambda p, a: p*(n+1)+a+1; s = Solver(name='cadical195')
    for p in range(N): s.add_clause([var(p, a) for a in range(2, n+1)])
    for a in range(2, n+1):
        for L, sg in ((a, 1), (n+2-a, -1)):
            for ch in chains_sigma(sig, range(N), L, sg): s.add_clause([-var(p, a) for p in ch])
    ok = s.solve(); cls = None
    if ok:
        ms = set(x for x in s.get_model() if x > 0)
        cls = {p: next(a for a in range(2, n+1) if var(p, a) in ms) for p in range(N)}
    s.delete(); return cls
def blocking(cls):
    """clause: some class a contains an a-cup or a b(a)-cap (as a chain in sigma).  Tseitin aux per term."""
    global nv
    terms = []
    for a in range(2, n+1):
        mem = sorted(p for p in cls if cls[p] == a)
        for L, sg in ((a, 1), (n+2-a, -1)):
            if L < 2 or len(mem) < L: continue
            for C in itertools.combinations(mem, L):
                lits = chain_lits(list(C), sg)
                if not lits: return None          # L == 2: any 2 points form the chain -> pi already invalid (cannot happen)
                nv += 1; t = nv
                for l in lits: outer.add_clause([-t, l])
                terms.append(t)
    outer.add_clause(terms); return len(terms)
t0 = time.time(); it = 0
print(f"START cegar N={N} n={n} triples={len(tri)} base_clauses={base} gon_clauses={ngon}", flush=True)
while it < MAXIT:
    if not outer.solve():
        print(f"RESULT cegar N={N} n={n} OUTER_UNSAT iterations={it} time={time.time()-t0:.0f}s => PART*({n}) holds for every {n}-gon-free signotope on {N} elements", flush=True)
        break
    m = outer.get_model(); sig = {abs(x): (1 if x > 0 else -1) for x in m if abs(x) <= len(tri)}
    cls = inner(sig)
    if cls is None:
        json.dump({str(k): v for k, v in zip(tri, [sig[tri[t]] for t in tri])}, open(f"{OUT}/counterexample_N{N}_n{n}.json", 'w'))
        print(f"RESULT cegar N={N} n={n} COUNTEREXAMPLE at iteration {it} (signotope saved) time={time.time()-t0:.0f}s", flush=True)
        break
    k = blocking(cls); it += 1
    if it % 200 == 0: print(f"it {it} terms {k} time {time.time()-t0:.0f}s", flush=True)
else:
    print(f"RESULT cegar N={N} n={n} CAP iterations={it} time={time.time()-t0:.0f}s (undecided)", flush=True)
