# UC-56 PROGRAM 2 (independent of lv54/bc56/blk56): exact W as a rational vector over ln(primes) (Fractions), signs by mpmath
# interval arithmetic (iv, 120 bits).  Families built from their descriptions with frozensets; union-closedness checked.
# W(F) = 2 sum_j delta_j f(S_j) - ln m,  f(S) = ln m - (1/m) sum_classes n ln n  (classes of T n S),  delta_j = (v_j - v_{j+1})/m.
# Parts: (1) killers: every level-union split (TOP, BOT, BLOCK, ORALL, LEVEL) and every single-point deletion (DL-point);
#        (2) Prop EB closed form vs direct, exact vector equality, random equal-frequency B x random G (RED: drop the c(1-c)ln g term);
#        (3) the (k, l) region of F_{k,l} = T(k,k-1,0) |x T(l,l-1,1) by the closed form (direct exact check for k, l <= 7).
# usage: ex56.py -> ex56.log
import sys, random, itertools
from fractions import Fraction as Fr
from collections import Counter
from mpmath import iv
iv.prec = 120
PR = {}
def lnv(n):  # ln n as {prime: Fraction}
    if n in PR: return dict(PR[n])
    v = Counter(); x = n; p = 2
    while p * p <= x:
        while x % p == 0: v[p] += 1; x //= p
        p += 1
    if x > 1: v[x] += 1
    PR[n] = {q: Fr(e) for q, e in v.items()}; return dict(PR[n])
def add(a, b, s=Fr(1)):
    r = dict(a)
    for k, v in b.items(): r[k] = r.get(k, Fr(0)) + s * v
    return {k: v for k, v in r.items() if v != 0}
def val(a):
    t = iv.mpf(0)
    for p, c in a.items(): t += iv.mpf(c.numerator) / c.denominator * iv.log(p)
    return t
def sign(a):
    if not a: return 0
    t = val(a); return 1 if t.a > 0 else (-1 if t.b < 0 else None)
def fl(a): return float(val(a).mid)
def uc(F): S = set(F); return all((A | B) in S for A in F for B in F)
def f_of(F, S):
    m = len(F); cl = Counter(T & S for T in F); r = lnv(m)
    for n in cl.values():
        if n > 1: r = add(r, lnv(n), Fr(-n, m))
    return r
def Wx(F):
    F = list(set(F)); m = len(F)
    if m <= 1: return {}
    U = frozenset().union(*F); cnt = Counter(x for T in F for x in T); vals = sorted(set(cnt.values()), reverse=True)
    r = {}; S = frozenset()
    for j, v in enumerate(vals):
        S = S | frozenset(x for x in U if cnt[x] == v); nv = vals[j + 1] if j + 1 < len(vals) else 0
        r = add(r, f_of(F, S), Fr(2 * (v - nv), m))
    return add(r, lnv(m), Fr(-1))
def trace(F, S): return list({T & S for T in F})
def levels(F):
    U = frozenset().union(*F); cnt = Counter(x for T in F for x in T); vals = sorted(set(cnt.values()), reverse=True)
    return [frozenset(x for x in U if cnt[x] == v) for v in vals], U, [Fr(v, len(F)) for v in vals]
def report(name, F):
    F = list(set(F)); assert uc(F), name; L, U, q = levels(F); WF = Wx(F); Lc = len(L)
    print('FAM %s m=%d n=%d levels=%s W(F)=%s = %.12f' % (name, len(F), len(U), [str(x) for x in q], WF, fl(WF)), flush=True)
    res = {}
    for s in range(1, (1 << Lc) - 1):
        Z = frozenset().union(*[L[i] for i in range(Lc) if s >> i & 1]); keep = U - Z
        res[s] = add(WF, Wx(trace(F, keep)), Fr(-1))  # margin of deleting Z
    def OR(s): return max(fl(res[s]), fl(res[(1 << Lc) - 1 - s]))
    top, bot = 1, 1 << (Lc - 1)
    print('  TOP slack %.12f sign(del L1) %s sign(del rest) %s' % (OR(top), sign(res[top]), sign(res[(1 << Lc) - 1 - top])), flush=True)
    print('  BOT slack %.12f  BLOCK max margin %.12f  ORALL min %.12f  LEVEL max %.12f' % (OR(bot), max(fl(v) for v in res.values()),
          min(OR(s) for s in res), max(fl(res[1 << i]) for i in range(Lc))), flush=True)
    print('  BLOCK signs', {s: sign(v) for s, v in res.items()}, flush=True)
    pm = {}
    for x in sorted(U): pm[x] = add(WF, Wx(trace(F, U - {x})), Fr(-1))
    best = max(pm, key=lambda x: fl(pm[x])); print('  DLPOINT best point %s margin %.12f sign %s ; #points with margin>=0: %d of %d' % (
        best, fl(pm[best]), sign(pm[best]), sum(1 for v in pm.values() if sign(v) in (1, 0)), len(U)), flush=True)
    return WF, res
def thr(pts, r, e): return [frozenset(c) for k in range(r, len(pts) + 1) for c in itertools.combinations(pts, k)] + ([frozenset()] if e else [])
def bcone(B, G):
    t = frozenset().union(*B); return [b for b in B if b != t] + [t | g for g in G]
def closed(B, G):  # Prop EB
    beta = len(B); t = frozenset().union(*B); b1 = sum(1 for b in B if min(t) in b); g = len(G); m = beta - 1 + g
    c = Fr(g, m); q1 = Fr(b1 - 1 + g, m); HT = add(lnv(m), lnv(g), -c)
    k = add({p: (2 * q1 - 1) * v for p, v in HT.items()}, lnv(g), -c * (1 - c))
    return add(k, Wx(G), c * c), k
if __name__ == '__main__':
    print('START ex56', flush=True)
    A4 = list(range(4)); A6 = list(range(10, 16))
    Bst = thr(A4, 3, 0); Gst = thr(A6, 5, 1); Fst = bcone(Bst, Gst)
    WF, _ = report('F* = T(4,3,0)|xT(6,5,1)', Fst)
    WB, WG = Wx(Bst), Wx(Gst); print('  W(B)=%s  W(G)=%s' % (WB, WG))
    print('  CERT (5/6)ln3 == W(F*):', WF == add({}, lnv(3), Fr(5, 6)), '; 3^25 < 5^18:', 3 ** 25 < 5 ** 18, '; 3^5 < 2^9:', 3 ** 5 < 2 ** 9, flush=True)
    B13 = [frozenset(s) for s in ({1, 2}, {0, 1, 2}, {0, 3}, {0, 1, 3}, {0, 2, 3}, {1, 2, 3}, {0, 1, 2, 3})]; G13 = thr(list(range(10, 15)), 4, 1)
    W13, _ = report('F13 = B7|xT(5,4,1)', bcone(B13, G13)); print('  CERT W(F13) == (9/13)ln13 - (84/169)ln7:', W13 == add(add({}, lnv(13), Fr(9, 13)), lnv(7), Fr(-84, 169)),
          '; 13^273 < 7^365:', 13 ** 273 < 7 ** 365, flush=True)
    report('F48 = T(5,4,0)|xT(6,3,1)', bcone(thr(list(range(5)), 4, 0), thr(A6, 3, 1)))
    B6 = thr(A4, 3, 1); G27 = [g | frozenset(e) for g in [frozenset(x + 10 for x in s) for s in B6] for k in range(3) for e in itertools.combinations((20, 21), k)]
    report('F27 = {01,02,12,012}|x(T(4,3,1) x Q_2)  [TOPSPLIT only]', bcone(thr([30, 31, 32], 2, 0), G27))
    Fd = [frozenset({98}), frozenset({99})] + [frozenset({98, 99}) | frozenset(e) for k in range(4) for e in itertools.combinations((1, 2, 3), k)]
    report('RED F_3 (UC-55 PK; TOPSPLIT holds)', Fd)
    # (2) Prop EB
    rng = random.Random(56); ok = bad = red = tested = 0
    def rclose(gs):
        S = set(gs); ch = True
        while ch:
            ch = False
            for A in list(S):
                for B in list(S):
                    if A | B not in S: S.add(A | B); ch = True
        return list(S)
    while tested < 400:
        nb = rng.randrange(2, 5); B = rclose([frozenset(x for x in range(nb) if rng.random() < .6) for _ in range(rng.randrange(2, 6))])
        B = [b for b in B if b] if rng.random() < .5 else B
        if len(B) < 2 or frozenset().union(*B) != frozenset(range(nb)): continue
        cnt = Counter(x for T in B for x in T)
        if len(set(cnt.values())) != 1: continue
        ng = rng.randrange(1, 5); G = rclose([frozenset(x + 10 for x in range(ng) if rng.random() < .5) for _ in range(rng.randrange(1, 5))] + [frozenset()])
        if len(G) < 2: continue
        tested += 1; F = bcone(B, G); cf, k = closed(B, G); d = Wx(F)
        if d == cf: ok += 1
        else: bad += 1
        g = len(G); m = len(B) - 1 + g; c = Fr(g, m)
        if add(cf, lnv(g), c * (1 - c)) != d: red += 1
    print('EB tested=%d exact_match=%d mismatch=%d ; RED (drop -c(1-c)ln g) mismatches=%d' % (tested, ok, bad, red), flush=True)
    # (3) region
    direct_ok = 0; kills = []
    for k in range(3, 41):
        for l in range(3, 41):
            B = thr(list(range(k)), k - 1, 0); G = thr(list(range(100, 100 + l)), l - 1, 1)
            beta, b1, g = k + 1, k, l + 2; m = beta - 1 + g; c = Fr(g, m); q1 = Fr(b1 - 1 + g, m)
            WB = {p: Fr(k - 1, k + 1) * v for p, v in lnv(k + 1).items()}; WG = {p: Fr(l - 2, l + 2) * v for p, v in lnv(l + 2).items()}
            kap = add({p: (2 * q1 - 1) * v for p, v in add(lnv(m), lnv(g), -c).items()}, lnv(g), -c * (1 - c)); WF = add(kap, WG, c * c)
            if k <= 7 and l <= 7:
                direct_ok += (Wx(bcone(B, G)) == WF and Wx(B) == WB and Wx(G) == WG)
            sB, sG = sign(add(WF, WB, Fr(-1))), sign(add(WF, WG, Fr(-1)))
            if sB == -1 and sG == -1: kills.append((k, l, round(fl(WF) - min(fl(WB), fl(WG)), 6)))
    print('REGION direct exact checks k,l<=7 ok=%d of 25' % direct_ok, flush=True)
    print('REGION kills (k,l) in 3..40: %d' % len(kills), kills[:40], flush=True)
    ks = sorted({k for k, l, _ in kills}); print('REGION k values', ks, flush=True)
    for k in ks[:12]: print('  k=%d l in %s' % (k, [l for kk, l, _ in kills if kk == k]), flush=True)
    print('RESULT ex56 done', flush=True)
