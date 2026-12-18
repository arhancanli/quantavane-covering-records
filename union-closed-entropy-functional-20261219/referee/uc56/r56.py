# Referee program for UC-56 (written from scratch; imports nothing from the lane).
# Families = frozenset of frozensets of hashable labels. W exact as {prime: Fraction}; signs by mpmath interval arithmetic.
import itertools, math, random, sys
from fractions import Fraction as Q
from collections import Counter
import mpmath
from mpmath import iv
iv.dps = 60

def fz(*xs): return frozenset(xs)
def primes_of(n):
    d, out, p = n, Counter(), 2
    while p * p <= d:
        while d % p == 0: out[p] += 1; d //= p
        p += 1
    if d > 1: out[d] += 1
    return out
def lnvec(n, coef):  # coef * ln n as vector
    return {p: coef * e for p, e in primes_of(n).items()}
def vadd(a, b, s=1):
    r = dict(a)
    for p, v in b.items(): r[p] = r.get(p, 0) + s * v
    return {p: v for p, v in r.items() if v != 0}
def vscale(a, s): return {p: s * v for p, v in a.items() if s * v != 0}
def ival(v):
    x = iv.mpf(0)
    for p, c in v.items(): x += iv.mpf(c.numerator) / c.denominator * iv.log(p)
    return x
def sign(v):
    if not v: return 0
    x = ival(v)
    if x.a > 0: return 1
    if x.b < 0: return -1
    raise RuntimeError('uncertified sign')
def fval(v): return float(mpmath.mpf(sum(mpmath.mpf(c.numerator) / c.denominator * mpmath.log(p) for p, c in v.items())))

def ground(F): return frozenset().union(*F)
def is_uc(F): return all((a | b) in F for a in F for b in F)
def trace(F, Y): return frozenset(A & Y for A in F)
def H(F, S):  # exact entropy of A n S, A uniform on F
    m = len(F); cnt = Counter(A & S for A in F)
    v = lnvec(m, Q(1))
    for c in cnt.values():
        if c > 1: v = vadd(v, lnvec(c, Q(c, m)), -1)
    return v
def levels(F):
    m = len(F); U = ground(F); fr = Counter()
    for A in F:
        for x in A: fr[x] += 1
    qs = sorted(set(fr.values()), reverse=True)
    return [(Q(q, m), frozenset(x for x in U if fr[x] == q)) for q in qs]
def W(F):
    m = len(F); Lv = levels(F); v = lnvec(m, Q(-1)) if m > 1 else {}
    S = frozenset()
    for j, (q, L) in enumerate(Lv):
        S = S | L; d = q - (Lv[j + 1][0] if j + 1 < len(Lv) else 0)
        v = vadd(v, vscale(H(F, S), 2 * d))
    return v
def Wfloat(F):  # independent float route straight from probabilities
    m = len(F); Lv = levels(F); w = -math.log(m); S = frozenset()
    for j, (q, L) in enumerate(Lv):
        S = S | L; d = float(q) - (float(Lv[j + 1][0]) if j + 1 < len(Lv) else 0.0)
        w += 2 * d * -sum(c / m * math.log(c / m) for c in Counter(A & S for A in F).values())
    return w

# constructions
def T(pts, r, e):
    pts = list(pts); out = {frozenset(c) for k in range(r, len(pts) + 1) for c in itertools.combinations(pts, k)}
    if e: out.add(frozenset())
    return frozenset(out)
def cone(B, G):
    t = ground(B); assert t in B and frozenset() in G and not (t & ground(G))
    return frozenset([b for b in B if b != t] + [t | g for g in G])
def prod(F, G): return frozenset(a | b for a in F for b in G)
def Qd(pts): return frozenset(frozenset(c) for k in range(len(pts) + 1) for c in itertools.combinations(pts, k))
def lab(p, n): return [p + str(i) for i in range(n)]

def analyse(name, F, out, points=True):
    U = ground(F); Lv = levels(F); w = W(F); wf = Wfloat(F); assert abs(fval(w) - wf) < 1e-10
    uc = is_uc(F)
    r = dict(name=name, m=len(F), n=len(U), L=len(Lv), uc=uc, W=w, Wf=fval(w))
    # level-union deletions
    best_blk, lvl = None, []
    for k in range(1, len(Lv)):
        for Zs in itertools.combinations(range(len(Lv)), k):
            Z = frozenset().union(*[Lv[i][1] for i in Zs]); mv = vadd(w, W(trace(F, U - Z)), -1)
            if k == 1: lvl.append((Zs[0], fval(mv), sign(mv)))
            if best_blk is None or fval(mv) > best_blk[1]: best_blk = (Zs, fval(mv), sign(mv))
    r['levels'] = lvl; r['block'] = best_blk
    if len(Lv) >= 2:
        L1 = Lv[0][1]; a = W(trace(F, L1)); b = W(trace(F, U - L1))
        mn = a if fval(a) < fval(b) else b; ts = vadd(w, mn, -1); r['top'] = (fval(ts), sign(ts), fval(a), fval(b))
    if points:
        pm = sorted(((fval(vadd(w, W(trace(F, U - {x})), -1)), x) for x in U), reverse=True)
        bx = pm[0][1]; r['pt'] = (bx, pm[0][0], sign(vadd(w, W(trace(F, U - {bx})), -1)), sum(1 for v, _ in pm if v >= 0), len(pm))
    out.write('FAM %s m=%d n=%d L=%d uc=%s W=%s =%.12f\n' % (name, r['m'], r['n'], r['L'], uc, fmtv(w), r['Wf']))
    out.write('   levels(q): %s\n' % ', '.join('%s:%d' % (q, len(L)) for q, L in Lv))
    out.write('   level-deletion margins: %s | best BLOCK %s %.12f sign %d\n' % (lvl, best_blk[0] if best_blk else None, best_blk[1] if best_blk else 0, best_blk[2] if best_blk else 0))
    if 'top' in r: out.write('   TOPSPLIT slack %.12f sign %d (W(F|L1)=%.12f W(F|U-L1)=%.12f)\n' % r['top'])
    if points: out.write('   DLPOINT best x=%s margin %.12f sign %d ; >=0 at %d of %d points\n' % r['pt'])
    return r
def fmtv(v): return ' + '.join('(%s)ln%d' % (c, p) for p, c in sorted(v.items())) or '0'

if __name__ == '__main__':
    out = open(sys.argv[1] if len(sys.argv) > 1 else 'r56.log', 'w')
    out.write('START r56\n')
    a, b = lab('a', 4), lab('b', 6)
    Fs = cone(T(a, 3, 0), T(b, 5, 1)); R = analyse('Fstar', Fs, out)
    target = vscale(lnvec(3, Q(1)), Q(5, 6)); out.write('   Fstar W == (5/6)ln3 : %s\n' % (R['W'] == target))
    out.write('   cert 3^25<5^18 %s ; 3^5<2^9 %s\n' % (3**25 < 5**18, 3**5 < 2**9))
    B7 = frozenset(frozenset(s) for s in ['12', '012', '03', '013', '023', '123', '0123'])
    F13 = cone(B7, T(lab('g', 5), 4, 1)); R = analyse('F13', F13, out)
    t13 = vadd(lnvec(13, Q(9, 13)), lnvec(7, Q(-84, 169))); out.write('   F13 W == (9/13)ln13-(84/169)ln7 : %s ; cert 13^273<7^365 %s\n' % (R['W'] == t13, 13**273 < 7**365))
    analyse('F48', cone(T(lab('a', 5), 4, 0), T(lab('g', 6), 3, 1)), out)
    B3 = frozenset(frozenset(s) for s in ['01', '02', '12', '012'])
    analyse('F27', cone(B3, prod(T(lab('g', 4), 3, 1), Qd(lab('q', 2)))), out)
    for d in range(2, 7):
        analyse('T431x(T431xQ%d)' % d, cone(T(lab('a', 4), 3, 1), prod(T(lab('g', 4), 3, 1), Qd(lab('q', d)))), out, points=False)
    # Theorem KK: exact W vs closed form, diagonal killers k = 3..14 (direct), closed form beyond
    for k in range(3, 15):
        Fk = cone(T(lab('a', k), k - 1, 0), T(lab('b', k), k - 1, 1))
        w = W(Fk); cf = vadd(lnvec(2 * (k + 1), Q(k, k + 1)), lnvec(k + 2, Q(-(k + 2), 2 * (k + 1))))
        wB = lnvec(k + 1, Q(k - 1, k + 1)); wG = lnvec(k + 2, Q(k - 2, k + 2))
        s1, s2, s3 = sign(vadd(w, wG, -1)), sign(vadd(wG, wB, -1)), sign(vadd(w, wB, -1))
        out.write('KK k=%d uc=%s L=%d W==closed:%s W=%.6f W(G)=%.6f W(B)=%.6f sign(W-WG)=%d sign(WG-WB)=%d killer=%s\n' % (
            k, is_uc(Fk), len(levels(Fk)), w == cf, fval(w), fval(wG), fval(wB), s1, s2, s1 < 0 and s3 < 0))
        if k in (7, 8): analyse('F_%d' % k, Fk, out)
    out.write('KK k=7 exact diff == (161/72)ln3-(7/2)ln2: %s ; 3^23>2^36 %s ; k=8 diff == (52/45)ln10-(8/9)ln18: %s ; 10^13>18^10 %s\n' % (
        vadd(lnvec(9, Q(5, 9)), vadd(lnvec(16, Q(7, 8)), lnvec(9, Q(-9, 16))), -1) == vadd(lnvec(3, Q(161, 72)), lnvec(2, Q(-7, 2))), 3**23 > 2**36,
        vadd(lnvec(10, Q(6, 10)), vadd(lnvec(18, Q(8, 9)), lnvec(10, Q(-10, 18))), -1) == vadd(lnvec(10, Q(52, 45)), lnvec(18, Q(-8, 9))), 10**13 > 18**10))
    out.write('RESULT r56 done\n'); out.close()
