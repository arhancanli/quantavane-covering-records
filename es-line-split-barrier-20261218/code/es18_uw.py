#!/usr/bin/env python3
"""ES-18 UW/SUMMAX test: per n-gon-free signotope, compare LP t* (program 1) with the uniform bound N / sum_a m_a(S),
m_a(S) = largest subset with no a-cup and no (n+2-a)-cap. UW: equality for every S. SUMMAX(n): N <= sum_a m_a(S).
Usage: es18_uw.py Nmax n  |  es18_uw.py bed FILE n"""
import sys, os
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import es18_fpart as P1
def summ(C, N, n): return sum(P1.price(C, N, a, n+2-a, [1]*N)[0] for a in range(2, n+1))
if sys.argv[1] == 'bed':
    fn, n = sys.argv[2], int(sys.argv[3]); P = sorted(P1.load(fn)); N = len(P); C = P1.chi_from_pts(P)
    ms = [P1.price(C, N, a, n+2-a, [1]*N)[0] for a in range(2, n+1)]
    print(f"RESULT es18_summax {fn.split('/')[-1]} n={n} N={N} m_a={ms} sum={sum(ms)} SUMMAX={'HOLDS' if N <= sum(ms) else 'FAILS'}", flush=True)
    sys.exit()
Nmax, n = int(sys.argv[1]), int(sys.argv[2]); level = [{}]
for N in range(2, Nmax):
    nxt = []; free = 0; uwfail = 0; smfail = 0; gapmax = F(0); ex = None
    for C in level:
        for D in P1.extend(C, N):
            if P1.max_gon(D, N+1, last_only=True) >= n: continue
            free += 1
            if N+1 < Nmax: nxt.append(D)
            s = summ(D, N+1, n); tf, cr = P1.tstar(D, N+1, n); u = F(N+1, s)
            if N+1 > s: smfail += 1
            if cr['lo'] > u:
                uwfail += 1
                if cr['lo'] - u > gapmax: gapmax = cr['lo'] - u; ex = (str(cr['lo']), str(u), cr['z'])
    level = nxt
    print(f"RESULT es18_uw N={N+1} n={n} free={free} SUMMAX_fail={smfail} UW_fail={uwfail} max_gap={gapmax} ex={ex}", flush=True)
