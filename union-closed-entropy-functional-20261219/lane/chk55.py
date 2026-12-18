# UC-55 PROGRAM 2 (independent of pair55.py / lv54.py / fac47.py): frozensets, Fraction levels, mpmath 30 digits.
# (1) all union-closed families on [n], n <= 4, by filtering every subfamily of 2^[n] (|F| >= 2): tallies of PAIRALL, PAIRSOME,
#     SUPALL, SUPSOME, SUPARB, PAIRARB, ORALL, ORARB, ORCH, WPAIR_lnm, WPAIR_H, DELTA, BLOCK; compared with pair55_a.json.
# (2) the PAIR IDENTITY W(F) = W_nu(F|X) + W_mu(F|Z) + Delta, Delta = sum_j (1 - 2 q_j)(I_j - I_{j-1}),
#     I_j = I(A_{S_j n X}; A_{S_j n Z}), checked on every split (level and arbitrary) of every family: max residual.
# (3) closed-form killer family F_d = {{a},{b}} u {{a,b} u T : T in 2^[d]}: W(F_d) = 2^d/(2^d+2) ln(1 + 2^(1-d)), W(trace ab) = ln3/3.
# (4) program-1 smallest witnesses re-evaluated; (5) REDS: wrong identity (factor 1 instead of 2), non-union-closed families.
import sys, json, itertools
from fractions import Fraction as Fr
from collections import Counter
from mpmath import mp, mpf, log
mp.dps = 30
def H(c):
    t = sum(c.values()); return log(t) - sum(v * log(v) for v in c.values() if v > 1) / t
def push(fam, S): c = Counter()
def pushc(fam, S):
    c = Counter()
    for T, w in fam.items(): c[T & S] += w
    return c
def levels(fam):
    tot = sum(fam.values()); U = frozenset().union(*fam); cnt = {x: sum(w for T, w in fam.items() if x in T) for x in U}
    vals = sorted(set(cnt.values()), reverse=True)
    return [(Fr(v, tot), frozenset(x for x in U if cnt[x] == v)) for v in vals], U
def Wmu(fam):
    if len(fam) <= 1: return mpf(0)
    L, U = levels(fam); S = frozenset(); J = mpf(0)
    for j, (q, lv) in enumerate(L):
        S = S | lv; nq = L[j + 1][0] if j + 1 < len(L) else 0; J += mpf((q - nq).numerator) / (q - nq).denominator * H(pushc(fam, S))
    return 2 * J - H(pushc(fam, U))
def tr(F, S): return {T: 1 for T in pushc({T: 1 for T in F}, S)}
def Wu(F): return Wmu({T: 1 for T in F})
def Wtr(F, S): return Wu(list(tr(F, S)))
def delta_mi(F, X, Z):
    fam = {T: 1 for T in F}; L, U = levels(fam); S = frozenset(); prev = mpf(0); D = mpf(0)
    for q, lv in L:
        S = S | lv; I = H(pushc(fam, S & X)) + H(pushc(fam, S & Z)) - H(pushc(fam, S))
        D += (1 - 2 * mpf(q.numerator) / q.denominator) * (I - prev); prev = I
    return D
def delta_w(F, X, Z):
    fam = {T: 1 for T in F}; return Wu(F) - Wmu(pushc(fam, X)) - Wmu(pushc(fam, Z))
def delta_red(F, X, Z):  # wrong identity: factor 1 on the frequency weight
    fam = {T: 1 for T in F}; L, U = levels(fam); S = frozenset(); prev = mpf(0); D = mpf(0)
    for q, lv in L:
        S = S | lv; I = H(pushc(fam, S & X)) + H(pushc(fam, S & Z)) - H(pushc(fam, S))
        D += (1 - mpf(q.numerator) / q.denominator) * (I - prev); prev = I
    return D
def stats(F):
    WF = Wu(F); L, U = levels({T: 1 for T in F}); r = {}
    lv = [x[1] for x in L]; n = len(lv)
    sp = []
    for k in range(1, n):
        for c in itertools.combinations(range(n), k):
            Z = frozenset().union(*[lv[i] for i in c]); X = U - Z
            if min(Z) <= min(X) if False else True: sp.append((Z, X, c))
    pts = sorted(U); arb = []
    for k in range(1, len(pts)):
        for c in itertools.combinations(pts, k): Z = frozenset(c); arb.append((Z, U - Z))
    res = mpf(0); resr = mpf(0)
    for Z, X in arb:
        a, b = delta_w(F, X, Z), delta_mi(F, X, Z); res = max(res, abs(a - b)); resr = max(resr, abs(a - delta_red(F, X, Z)))
    r['res'] = res; r['resred'] = resr; r['OW'] = WF
    if n < 2: return r
    T = {Z: Wtr(F, Z) for Z, X, c in sp}
    r['BLOCK'] = max(WF - T[X] for Z, X, c in sp)
    pr = [(Z, X, c) for Z, X, c in sp if 0 in c]   # each unordered pair once (Z holds the top level)
    r['PAIRALL'] = min(2 * WF - T[Z] - T[X] for Z, X, c in pr); r['PAIRSOME'] = max(2 * WF - T[Z] - T[X] for Z, X, c in pr)
    r['SUPALL'] = min(WF - T[Z] - T[X] for Z, X, c in pr); r['SUPSOME'] = max(WF - T[Z] - T[X] for Z, X, c in pr)
    r['ORALL'] = min(WF - min(T[Z], T[X]) for Z, X, c in pr)
    r['ORCH'] = min(WF - min(T[Z], T[X]) for Z, X, c in pr if c == tuple(range(len(c))))
    wl = []; wh = []
    for Z, X, c in pr:
        a, b = log(len(tr(F, Z))), log(len(tr(F, X))); wl.append(WF - (a * T[Z] + b * T[X]) / (a + b))
        a, b = H(pushc({t: 1 for t in F}, Z)), H(pushc({t: 1 for t in F}, X)); wh.append(WF - (a * T[Z] + b * T[X]) / (a + b))
    r['WPAIR_lnm'] = min(wl); r['WPAIR_H'] = min(wh)
    r['DELTA'] = min(delta_w(F, X, Z) for Z, X, c in pr)
    A = {Z: Wtr(F, Z) for Z, X in arb}
    r['SUPARB'] = min(WF - A[Z] - A[X] for Z, X in arb); r['PAIRARB'] = min(2 * WF - A[Z] - A[X] for Z, X in arb)
    r['ORARB'] = min(WF - min(A[Z], A[X]) for Z, X in arb)
    return r
def allfams(n, uc=True):
    P = [frozenset(i for i in range(n) if s >> i & 1) for s in range(1 << n)]
    for bits in range(1, 1 << (1 << n)):
        F = [P[i] for i in range(1 << n) if bits >> i & 1]
        if len(F) < 2: continue
        S = set(F)
        if uc == all((A | B) in S for A in F for B in F): yield F
TOL = mpf('1e-20'); KEYS = ['BLOCK', 'PAIRALL', 'PAIRSOME', 'SUPALL', 'SUPSOME', 'SUPARB', 'PAIRARB', 'ORALL', 'ORARB', 'ORCH', 'WPAIR_lnm', 'WPAIR_H', 'DELTA', 'OW']
if __name__ == '__main__':
    cnt = Counter(); mn = {}; small = {}; RES = mpf(0); RESRED = mpf(0); nf = 0; multi = 0
    for n in range(1, 5):
        for F in allfams(n):
            nf += 1; r = stats(F); RES = max(RES, r['res']); RESRED = max(RESRED, r['resred'])
            if 'BLOCK' in r: multi += 1
            for k in KEYS:
                if k in r:
                    mn[k] = min(mn.get(k, mpf(9)), r[k])
                    if r[k] < -TOL:
                        cnt[k] += 1; key = (len(F), len(frozenset().union(*F)))
                        if k not in small or key < small[k][0]: small[k] = (key, sorted(sorted(T) for T in F))
    print('PROGRAM2 fams=%d multi=%d identity_maxres=%s red_wrong_identity_maxres=%s' % (nf, multi, mp.nstr(RES, 5), mp.nstr(RESRED, 6)))
    print('P2FAILS', dict(cnt)); print('P2MIN', {k: mp.nstr(v, 12) for k, v in mn.items()})
    for k in sorted(small): print('P2SMALLEST', k, small[k][0], small[k][1])
    p1 = json.load(open(sys.argv[1]))
    for k in KEYS:
        a, b = p1['fail'].get(k), cnt.get(k, 0); print('COMPARE', k, 'p1', a, 'p2', b, 'MATCH' if a == b else 'DIFF')
    # (3) closed-form killer F_d
    for d in range(2, 9):
        a, b = 'a', 'b'; F = [frozenset([a]), frozenset([b])] + [frozenset([a, b]) | frozenset(c) for k in range(d + 1) for c in itertools.combinations(range(d), k)]
        WF = Wu(F); cf = mpf(2) ** d / (2 ** d + 2) * log(1 + mpf(2) ** (1 - d)); Wab = Wtr(F, frozenset([a, b])); Wc = Wtr(F, frozenset(range(d)))
        la, lb = log(3), d * log(2); wl = WF - (la * Wab + lb * Wc) / (la + lb)
        print('FD d=%d m=%d W=%s closed=%s diff=%s W(ab)=%s (ln3/3=%s) W(cube)=%s PAIR=2W-W(ab)-W(cube)=%s OR=%s WPAIR_lnm=%s' % (
            d, len(F), mp.nstr(WF, 12), mp.nstr(cf, 12), mp.nstr(WF - cf, 3), mp.nstr(Wab, 12), mp.nstr(log(3) / 3, 12), mp.nstr(Wc, 6),
            mp.nstr(2 * WF - Wab - Wc, 12), mp.nstr(WF - min(Wab, Wc), 12), mp.nstr(wl, 12)))
    # (4) program-1 witnesses (n = 5 and structured)
    for fn in sys.argv[2:]:
        p = json.load(open(fn))
        for k, v in sorted(p['small'].items()):
            if len(v['F']) > 40: continue
            F = [frozenset(i for i in range(v['n']) if T >> i & 1) for T in v['F']]; r = stats(F)
            print('WITNESS', fn.split('_')[-1], k, v['key'], sorted(sorted(T) for T in F) if len(F) <= 12 else '...', 'p2 value', mp.nstr(r.get(k, mpf(0)), 12), 'confirmed' if r.get(k, 0) < -TOL else 'NOT', 'ORALL', mp.nstr(r.get('ORALL', 0), 6), 'BLOCK', mp.nstr(r.get('BLOCK', 0), 6))
    # (5) RED: non-union-closed families on <= 3 points must be able to fail ORALL / ORARB / BLOCK
    rc = Counter(); ex = {}
    for n in range(2, 4):
        for F in allfams(n, uc=False):
            r = stats(F)
            for k in ('ORALL', 'ORARB', 'BLOCK'):
                if k in r and r[k] < -TOL:
                    rc[k] += 1
                    if k not in ex: ex[k] = (sorted(sorted(T) for T in F), mp.nstr(r[k], 10))
    print('RED nonUC fails', dict(rc), ex)
    print('RESULT chk55 done')
