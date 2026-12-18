#!/usr/bin/env python3
"""ES-15 cross-check of a HALF family certificate with the PROGRAM-1 definitions (cup/cap split convexity, 3-literal
signotope clauses, CaDiCaL 1.5): UNSAT of [signotope + no n-gon + every T in the family contains an (n-1)-gon] proves HALF(n)
at N (every n-gon-free signotope on N elements has a need-subset with no (n-1)-gon: the family members are candidates).
Usage: es15_famcheck.py half_fam_N12_n6.json [--drop k]   (--drop k removes the last k members: red, must become SAT)"""
import sys, json, itertools
from pysat.solvers import Solver
F = json.load(open(sys.argv[1])); N, n = F["N"], F["n"]; fam = F["T"]
if "--drop" in sys.argv: fam = fam[:len(fam) - int(sys.argv[sys.argv.index("--drop") + 1])]
tri = {t: i + 1 for i, t in enumerate(itertools.combinations(range(N), 3))}; top = len(tri); cl = []
def splits(X):
    mid = X[1:-1]
    for msk in range(1 << len(mid)):
        lo = [X[0]] + [mid[i] for i in range(len(mid)) if msk >> i & 1] + [X[-1]]
        up = [X[0]] + [mid[i] for i in range(len(mid)) if not msk >> i & 1] + [X[-1]]
        yield [tri[tuple(lo[t:t+3])] for t in range(len(lo)-2)] + [-tri[tuple(up[t:t+3])] for t in range(len(up)-2)]
for q in itertools.combinations(range(N), 4):
    ts = [tri[c] for c in itertools.combinations(q, 3)]
    for p, r, s in itertools.combinations(range(4), 3): cl.append([-ts[p], ts[r], -ts[s]]); cl.append([ts[p], -ts[r], ts[s]])
for X in itertools.combinations(range(N), n):
    for lits in splits(X): cl.append([-l for l in lits])
SEL = []
for T in fam:
    top += 1; sel = top; SEL.append(sel); big = [-sel]
    for X in itertools.combinations(sorted(T), n - 1):
        for lits in splits(X):
            top += 1; big.append(top)
            for l in lits: cl.append([-top, l])
    cl.append(big)
with Solver(name="cd15", bootstrap_with=cl) as S:
    r = S.solve(assumptions=SEL)
    if not r and "--minimize" in sys.argv:
        keep = [s for s in SEL if s in set(S.get_core())]
        for s in list(keep):
            trial = [x for x in keep if x != s]
            if not S.solve(assumptions=trial): keep = trial
        mins = [fam[SEL.index(s)] for s in keep]
        print("MINIMAL", len(mins), json.dumps(mins), flush=True)
        json.dump({"N": N, "n": n, "need": F["need"], "T": mins}, open(sys.argv[1].replace(".json", "_min.json"), "w"))
print(f"RESULT es15_famcheck file={sys.argv[1]} N={N} n={n} members={len(fam)} {'SAT' if r else 'UNSAT'}", flush=True)
