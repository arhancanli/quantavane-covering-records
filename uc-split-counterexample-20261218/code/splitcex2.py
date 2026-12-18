# Program 2 (independent of fac47/owE): SPLIT-point counterexample C(k) = {0, {x}} u {x u S : S in [k], |S| >= k-1}.
# W(G) = 2 I(G) - ln|G|, I(G) = Lovasz integral of S -> H(A n S) at the frequency vector, computed level by level over the
# DISTINCT frequency values (theta-intervals), in mpmath with 60 digits; members as frozensets, entropies by Counter.
# Also the closed forms (derived in the claim) for SPLIT(x), SPLIT(y) and DL(y).
import sys, mpmath as mp
from collections import Counter
mp.mp.dps = 60
def I(G, U):
    m = len(G); fr = {u: mp.mpf(sum(1 for S in G if u in S)) / m for u in U}
    lev = sorted(set(fr.values()), reverse=True) + [mp.mpf(0)]; tot = mp.mpf(0)
    for a, b in zip(lev, lev[1:]):
        T = frozenset(u for u in U if fr[u] >= a); C = Counter(S & T for S in G)
        tot += (a - b) * -sum(mp.mpf(c) / m * mp.log(mp.mpf(c) / m) for c in C.values())
    return tot
def W(G, U): return 2 * I(G, U) - mp.log(len(G)) if len(G) > 1 else mp.mpf(0)
def h(t): return -t * mp.log(t) - (1 - t) * mp.log(1 - t)
for k in [int(a) for a in sys.argv[1:]]:
    U = ['x'] + list(range(k)); full = frozenset(range(k))
    F = {frozenset(), frozenset(['x']), full | {'x'}} | {(full - {i}) | {'x'} for i in range(k)}
    m = len(F); WF = W(F, U); best = None; rows = []
    for u in U:
        F1 = {S - {u} for S in F if u in S}; F0 = {S for S in F if u not in S}; Uu = [v for v in U if v != u]
        mar = WF - mp.mpf(len(F1)) / m * W(F1, Uu) - mp.mpf(len(F0)) / m * W(F0, Uu)
        dl = WF - W({S - {u} for S in F}, Uu)
        rows.append((u, mar, dl)); best = mar if best is None else max(best, mar)
    M = k + 3; cx = (4 * h(mp.mpf(1) / M) + (k - 3) * mp.log(M) - (k - 2) * mp.log(k + 2)) / M
    cy = (4 * h(mp.mpf(1) / M) + (k - 3) * mp.log(M) - (k - 2) * mp.log(k) - mp.log(3) + mp.mpf(4) / 3 * mp.log(2)) / M
    sx = [r for r in rows if r[0] == 'x'][0]; sy = [r for r in rows if r[0] == 0][0]
    print('k=%d n=%d m=%d maxSPLIT %s  SPLIT(x) %s closed %s  SPLIT(y) %s closed %s  minDL %s maxDL %s' % (
        k, k + 1, m, mp.nstr(best, 12), mp.nstr(sx[1], 10), mp.nstr(cx, 10), mp.nstr(sy[1], 10), mp.nstr(cy, 10),
        mp.nstr(min(r[2] for r in rows), 8), mp.nstr(max(r[2] for r in rows), 8)), flush=True)
