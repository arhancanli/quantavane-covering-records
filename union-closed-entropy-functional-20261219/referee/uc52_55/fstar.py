# Referee spot check of UC-56 F* and F_7 against LEVEL-DL / BLOCK-DL / TOPSPLIT with the referee's own W (ucw.py).
import sys, os, math, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ucw import W, trace, union, bits, levels
from mpmath import mp, mpf, log
mp.dps = 40
def T(k, j, empty):  # all j-subsets of a k-set, plus the full set, plus empty if asked (sets on bits 0..k-1)
    F = {sum(1 << x for x in c) for c in itertools.combinations(range(k), j)} | {(1 << k) - 1}
    if empty: F.add(0)
    return F
def bcone(B, kB, G):  # B |x G: B minus its top, plus top u (G shifted past B)
    t = (1 << kB) - 1
    return sorted((B - {t}) | {t | (S << kB) for S in G})
def closed(F): s = set(F); return all((a | b) in s for a in F for b in F)
def report(name, F):
    U = union(F); w = W(F); lv, cnt = levels({T_: 1 for T_ in F}); Ls = [L for q, L in lv]
    lev = [w - W(trace(F, U & ~L)) for L in Ls]
    blk = max(w - W(trace(F, U & ~sum(c))) for r in range(1, len(Ls)) for c in itertools.combinations(Ls, r))
    top = w - min(W(trace(F, Ls[0])), W(trace(F, U & ~Ls[0])))
    dlp = max(w - W(sorted({T_ & ~(1 << x) for T_ in F})) for x in bits(U))
    print("%s: union-closed %s m %d n %d levels %s W %.15f | LEVEL margins %s | best BLOCK %.12f | TOPSPLIT slack %.12f | best DL-point %.6f"
          % (name, closed(F), len(F), bin(U).count('1'), [(q, bin(L).count('1')) for q, L in lv], w, ['%.12f' % x for x in lev], blk, top, dlp))
    return w
Fs = bcone(T(4, 3, 0), 4, T(6, 5, 1)); w = report("F*", Fs)
print("F* exact: (5/6)ln3 = %.15f ; (3/5)ln5 = %.15f ; (3/2)ln2 = %.15f" % (5 / 6 * math.log(3), 0.6 * math.log(5), 1.5 * math.log(2)))
print("F* certificate ints: 3^25 < 5^18:", 3 ** 25 < 5 ** 18, " 3^5 < 2^9:", 3 ** 5 < 2 ** 9)
for k in (7, 8, 9):
    F = bcone(T(k, k - 1, 0), k, T(k, k - 1, 1)); report("F_%d" % k, F)
    cf = mpf(k) / (k + 1) * log(2 * (k + 1)) - mpf(k + 2) / (2 * (k + 1)) * log(k + 2); print("   closed form W(F_%d) = %s" % (k, mp.nstr(cf, 15)))
