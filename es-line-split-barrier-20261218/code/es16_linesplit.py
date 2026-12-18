#!/usr/bin/env python3
"""ES-16 INVENT (18 Dec 2026): LINESPLIT(n): every n-gon-free set S is cut by a straight line into two (n-1)-gon-free parts
(=> SPLIT2(n) => HALF(n) => ES(n) = 2^(n-2)+1).  LINEHALF(n): some line-cut side with >= |S|/2 points is (n-1)-gon-free.
Order-type test: a bipartition is line-separable iff it is cut by the line through two points p, q (each of p, q placed on
either side): sides {r : chi(p,q,r) = +1} and {r : chi(p,q,r) = -1}; plus the trivial cut (all, empty).
Bank: ALL pentagon-free signotopes on N = 8 (n = 5), then N = 7; stops at the first counterexample to each statement."""
import os, itertools, time, json
from pysat.solvers import Solver
D = os.path.dirname(os.path.abspath(__file__)) + "/.."; t0 = time.time()
src = open(D + "/code/es16_profile.py").read(); exec(src[src.index("def sig_from_pts"):src.index("bank = []")])
def chi(s, i, j, k):
    a = [i, j, k]; sg = 1
    for x in range(3):
        for y in range(2 - x):
            if a[y] > a[y + 1]: a[y], a[y + 1] = a[y + 1], a[y]; sg = -sg
    return sg * s[tuple(a)]
ce = {"LINESPLIT": None, "LINEHALF": None}; cnt = 0
for N in (8, 7):
    tri_, cl = sigclauses(N, 5); inv = {v: t for t, v in tri_.items()}; full = (1 << N) - 1
    with Solver(name='cd15', bootstrap_with=cl) as S:
        while S.solve():
            m = S.get_model(); s = {inv[abs(l)]: (1 if l > 0 else -1) for l in m if abs(l) in inv}; S.add_clause([-l for l in m if abs(l) in inv]); cnt += 1
            G = [sum(1 << p for p in g) for g in gons(N, s, 4)]
            free = lambda A: not any((g & A) == g for g in G)
            cuts = set()
            for p, q in itertools.combinations(range(N), 2):
                L = sum(1 << r for r in range(N) if r not in (p, q) and chi(s, p, q, r) > 0)
                for a in (0, 1 << p): 
                    for b in (0, 1 << q): cuts.add(L | a | b)
            ls = any(free(A) and free(full ^ A) for A in cuts)
            lh = any((2 * bin(A).count('1') >= N and free(A)) or (2 * bin(full ^ A).count('1') >= N and free(full ^ A)) for A in cuts)
            for k, ok in (("LINESPLIT", ls), ("LINEHALF", lh)):
                if not ok and ce[k] is None:
                    ce[k] = {"N": N, "n": 5, "sig": "".join('+' if s[t] > 0 else '-' for t in itertools.combinations(range(N), 3)), "set_index": cnt}
                    print(f"COUNTEREXAMPLE {k} N={N} set#{cnt} 4-gons={len(G)} sig={ce[k]['sig']} [{time.time()-t0:.0f}s]", flush=True)
            if all(ce.values()): break
    if all(ce.values()): break
    print(f"N={N} done sets={cnt} [{time.time()-t0:.0f}s]", flush=True)
json.dump(ce, open(D + "/runs/es16_20261218/linesplit_ce.json", "w"))
print(f"RESULT es16_linesplit sets_tested={cnt} LINESPLIT={'FALSE' if ce['LINESPLIT'] else 'HOLDS'} LINEHALF={'FALSE' if ce['LINEHALF'] else 'HOLDS'} time={time.time()-t0:.0f}s", flush=True)
