#!/usr/bin/env python3
"""ES-15: SPLIT2(n) and QUAD(n) (INVENT) on named realised beds, program-2 convexity (chirotope inside-triangle).
SPLIT2: 2-colouring, no monochromatic (n-1)-gon.  QUAD: 2^(n-4) colours, no monochromatic convex 4-set (each class <= 4 points).
Usage: es15_beds.py file:n [file:n ...]   (files: integer 'x y' per line, last two tokens)"""
import sys, itertools, time
from pysat.solvers import Solver
exec(open(__file__.replace("es15_beds.py", "es15_factory.py")).read().split("def frames")[0].split("D = os.path")[0])
src = open(__file__.replace("es15_beds.py", "es15_factory.py")).read()
exec(src[src.index("def chi"):src.index("def frames")]); exec(src[src.index("def sig_from_pts"):src.index("for f in sorted")])
def colourable(N, edges, C):
    v = lambda p, c: p * C + c + 1; cl = [[v(p, c) for c in range(C)] for p in range(N)]
    for g in edges:
        P = [p for p in range(N) if g >> p & 1]
        for c in range(C): cl.append([-v(p, c) for p in P])
    with Solver(name='g4', bootstrap_with=cl) as S:
        if not S.solve(): return None
        m = S.get_model(); return [next(c for c in range(C) if m[v(p, c) - 1] > 0) for p in range(N)]
for a in sys.argv[1:]:
    f, n = a.rsplit(':', 1); n = int(n); t0 = time.time()
    N, s = sig_from_pts([tuple(int(float(t)) for t in l.split()[-2:]) for l in open(f) if len(l.split()) >= 2])
    G, c4 = gonmasks(N, s, n - 1); Gn, _ = gonmasks(N, s, n); Q = [sum(1 << p for p in X) for X in c4 if c4[X]]
    sp = colourable(N, G, 2); qd = colourable(N, Q, 2 ** (n - 4))
    print(f"RESULT es15_beds {f.split('/')[-1]} N={N} n={n} n-gons={len(Gn)} (n-1)-gons={len(G)} convex4={len(Q)} "
          f"SPLIT2={'HOLDS ' + ''.join(map(str, sp)) if sp else 'FAILS'} QUAD={'HOLDS ' + ''.join(map(str, qd)) if qd else 'FAILS'} [{time.time()-t0:.0f}s]", flush=True)
