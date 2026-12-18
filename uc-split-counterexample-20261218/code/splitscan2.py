# Program 2 scan: D(k,c) = {emptyset, {x1}, {x1,x2}, ..., {x1..xc}} u {X u S : S subset [k], |S| >= k-1}, X = {x1..xc};
# SPLIT-point margins (max over all points) in mpmath via splitcex2.W (independent of fac47). Prints failures with n minimal.
import sys, mpmath as mp; sys.path.insert(0, __file__.rsplit('/', 1)[0]); from splitcex2 import W
def D(k, c):
    X = frozenset('x%d' % j for j in range(1, c + 1)); full = frozenset(range(k))
    F = {frozenset('x%d' % j for j in range(1, i + 1)) for i in range(c + 1)} | {X | full} | {X | (full - {i}) for i in range(k)}
    return F, sorted(X) + list(range(k))
def maxsplit(F, U):
    m = len(F); WF = W(F, U); best = None
    for u in U:
        F1 = {S - {u} for S in F if u in S}; F0 = {S for S in F if u not in S}
        if not F1 or not F0: continue
        Uu = [v for v in U if v != u]; mar = WF - mp.mpf(len(F1)) / m * W(F1, Uu) - mp.mpf(len(F0)) / m * W(F0, Uu)
        best = mar if best is None else max(best, mar)
    return best, WF
res = []
for c in range(1, 7):
    for k in range(2, 22 - c):
        F, U = D(k, c); b, WF = maxsplit(F, U); res.append((k + c, c, k, len(F), b, WF))
        if b < 0: print('FAIL n=%d c=%d k=%d m=%d maxSPLIT %s W(F) %s' % (k + c, c, k, len(F), mp.nstr(b, 10), mp.nstr(WF, 8)), flush=True); break
best = min([r for r in res if r[4] < 0], default=None)
print('RESULT splitscan2 smallest_fail', best and 'n=%d c=%d k=%d m=%d margin %s' % (best[0], best[1], best[2], best[3], mp.nstr(best[4], 12)))
