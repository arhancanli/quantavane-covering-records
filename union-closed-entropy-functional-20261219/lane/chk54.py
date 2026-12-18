# UC-54 PROGRAM 2 (independent of lv54.py: frozenset families, Fraction thresholds, mpmath 30 digits, brute-force
# enumeration of all union-closed families on n <= 4 by filtering every subfamily of 2^[n]).
# Checks: (1) margins W(F) - W(F|U-L_i) directly from the definition (theta-integral form of the Lovasz extension);
# (2) the identity  margin_i = (2 q_i - 1) Hc + 2 MI + M  with Hc = ln m - H(nu), MI via the 4-entropy formula
#     I(A_Z; A_{X-S_j} | A_{S_j-Z}) = f(S_j) + f(X) - f(S_j - Z) - f(U),  M = W_nu - W_u by a weighted W;
#     and margin_i = NAIVE_i + 2 dJ_i  (NAIVE = 2 T1 - ln(m/m'),  dJ = Lovasz integral of X under nu minus under u);
# (3) variant tallies and the smallest family per category; (4) REDS: a non-union-closed family must fail LEVEL-DL;
#     a wrong identity (MI weight 1) must show a residual.
# usage: chk54.py [jsonfile-of-program-1 to compare smallest keys]
import sys, json, itertools
from fractions import Fraction as Fr
from collections import defaultdict
import mpmath as mp
mp.mp.dps = 30
def H(weights):  # entropy (nats) of a weight dict
    tot = sum(weights.values()); return mp.log(tot) - mp.fsum(mp.mpf(w) * mp.log(w) for w in weights.values() if w > 1) / tot
def push(fam, S):  # fam: dict frozenset -> integer weight ; law of T n S
    d = defaultdict(int)
    for T, w in fam.items(): d[T & S] += w
    return d
def Wmu(fam):
    tot = sum(fam.values()); U = frozenset().union(*fam.keys())
    if len(fam) <= 1: return mp.mpf(0)
    p = {x: Fr(sum(w for T, w in fam.items() if x in T), tot) for x in U}
    vals = sorted(set(p.values()), reverse=True) + [Fr(0)]
    I = mp.mpf(0)
    for a, b in zip(vals, vals[1:]):
        S = frozenset(x for x in U if p[x] >= a); I += mp.mpf(a - b) * H(push(fam, S))
    return 2 * I - H(push(fam, U))
def unif(F): return {frozenset(T): 1 for T in F}
def analyse(F):
    fam = unif(F); m = len(F); U = frozenset().union(*F)
    p = {x: Fr(sum(1 for T in F if x in T), m) for x in U}; vals = sorted(set(p.values()), reverse=True)
    if len(vals) < 2: return None
    levels = [frozenset(x for x in U if p[x] == v) for v in vals]; dl = [a - b for a, b in zip(vals, vals[1:] + [Fr(0)])]
    pref = [frozenset().union(*levels[:j + 1]) for j in range(len(levels))]
    f = lambda S: H(push(fam, S)); WF = Wmu(fam); out = []
    for i, Z in enumerate(levels):
        X = U - Z; nu = push(fam, X); u = {R: 1 for R in nu}
        WG = Wmu(u); marg = WF - WG; Hc = mp.log(m) - H(nu)
        MI = mp.fsum(mp.mpf(dl[j]) * (f(pref[j]) + f(X) - f(pref[j] - Z) - f(U)) for j in range(i, len(levels)))
        M = Wmu(nu) - WG; q = mp.mpf(vals[i])
        naive = 2 * (q * Hc + MI) - (mp.log(m) - mp.log(len(nu)))
        out.append(dict(q=vals[i], marg=marg, Hc=Hc, MI=MI, M=M, naive=naive, res=marg - ((2 * q - 1) * Hc + 2 * MI + M),
                        res_bad=marg - ((2 * q - 1) * Hc + MI + M), dJ=(marg - naive) / 2))
    pre = [WF - Wmu(unif({T - pref[j] for T in F})) for j in range(len(levels) - 1)]
    suf = [WF - Wmu(unif({T & pref[j] for T in F})) for j in range(len(levels) - 1)]
    return out, pre, suf
def is_uc(F): return all((A | B) in F for A in F for B in F)
def allfams(n, uc=True):
    sets = [frozenset(i for i in range(n) if s >> i & 1) for s in range(1 << n)]
    for bits in range(1, 1 << (1 << n)):
        F = {sets[s] for s in range(1 << n) if bits >> s & 1}
        if len(F) >= 2 and is_uc(F) == uc: yield F
TOL = mp.mpf('1e-20'); small = {}; cnt = defaultdict(int); stats = dict(maxres=mp.mpf(0), maxres_bad=mp.mpf(0), minmarg=mp.mpf(9), fams=0, multi=0)
def note(c, F):
    cnt[c] += 1; key = (len(F), len(frozenset().union(*F)))
    if c not in small or key < small[c][0]: small[c] = (key, sorted(sorted(T) for T in F))
for n in range(1, 5):
    for F in allfams(n):
        stats['fams'] += 1; a = analyse(F)
        if a is None: continue
        stats['multi'] += 1; R, pre, suf = a; mg = [r['marg'] for r in R]
        stats['maxres'] = max(stats['maxres'], max(abs(r['res']) for r in R)); stats['maxres_bad'] = max(stats['maxres_bad'], max(abs(r['res_bad']) for r in R))
        stats['minmarg'] = min(stats['minmarg'], max(mg))
        if max(mg) < -TOL: note('LEVEL', F)
        if mg[0] < -TOL: note('TOP', F)
        if mg[-1] < -TOL: note('BOT', F)
        if max(mg[0], mg[-1]) < -TOL: note('ENDS', F)
        if max(pre) < -TOL: note('PREFIXDEL', F)
        if max(suf) < -TOL: note('SUFFIXDEL', F)
        if max(pre + suf) < -TOL: note('CHAIN', F)
        if max(r['naive'] for r in R) < -TOL: note('NAIVE', F)
        if not any((r['q'] >= Fr(1, 2) or r['Hc'] < TOL) and r['M'] >= -TOL for r in R): note('TB', F)
        if not any((2 * mp.mpf(r['q']) - 1) * r['Hc'] + r['M'] >= -TOL for r in R): note('TB_noMI', F)
        if R[mg.index(max(mg))]['M'] < -TOL: note('MBEST', F)
        if sum(mg) < -TOL: note('AVG_unif', F)
        if not any(r['naive'] >= -TOL and r['dJ'] >= -TOL for r in R): note('NJ', F)
        if R[0]['dJ'] < -TOL: note('DJTOP', F)
print('PROGRAM2 labelled n<=4: fams=%d multi=%d maxres=%s minmarg(best level)=%s red(MI weight 1) max|res|=%s (must be large)' % (
    stats['fams'], stats['multi'], mp.nstr(stats['maxres'], 3), mp.nstr(stats['minmarg'], 6), mp.nstr(stats['maxres_bad'], 3)))
print('PROGRAM2 fails', dict(cnt))
for c in sorted(small): print('P2SMALLEST', c, small[c][0], small[c][1])
# exact numbers for the smallest witnesses (printed for the claim)
for c in ('TOP', 'BOT', 'TB', 'TB_noMI', 'PREFIXDEL', 'SUFFIXDEL', 'NAIVE'):
    if c in small:
        F = {frozenset(T) for T in small[c][1]}; R, pre, suf = analyse(F)
        print('EXACT', c, small[c][1], 'W(F)=%s' % mp.nstr(Wmu(unif(F)), 15), ' | '.join('q=%s marg=%s Hc=%s MI=%s M=%s naive=%s' % (r['q'], mp.nstr(r['marg'], 12), mp.nstr(r['Hc'], 12), mp.nstr(r['MI'], 12), mp.nstr(r['M'], 12), mp.nstr(r['naive'], 12)) for r in R),
              'pre=%s suf=%s' % ([mp.nstr(x, 12) for x in pre], [mp.nstr(x, 12) for x in suf]))
# RED 1: non-union-closed families must be able to fail LEVEL-DL
red = None
for n in range(2, 4):
    for F in allfams(n, uc=False):
        a = analyse(F)
        if a and max(r['marg'] for r in a[0]) < -mp.mpf('1e-6'): red = F; break
    if red: break
print('RED non-UC LEVEL-DL failure:', sorted(sorted(T) for T in red) if red else None, 'best margin', mp.nstr(max(r['marg'] for r in analyse(red)[0]), 12) if red else '-')
if len(sys.argv) > 1:
    P1 = json.load(open(sys.argv[1]))['small']
    for c in sorted(small):
        k1 = P1.get(c, {}).get('key'); print('COMPARE', c, 'P2', list(small[c][0]), 'P1', k1, 'MATCH' if k1 == list(small[c][0]) else 'DIFF')
print('RESULT chk54 done')
if len(sys.argv) > 2:   # independent re-check of program 1's smallest witnesses (bitmask families) for the n = 5 categories
    P1 = json.load(open(sys.argv[2]))['small']
    for c in ('HALFLEVEL', 'AVG_unif', 'AVG_delta', 'AVG_size', 'NAIVE_BEST', 'ENDS'):
        if c not in P1 or len(P1[c]['F']) > 40: continue
        n = P1[c]['n']; F = {frozenset(i for i in range(n) if T >> i & 1) for T in P1[c]['F']}; R, pre, suf = analyse(F)
        mg = [r['marg'] for r in R]; half = [r['marg'] for r in R if r['q'] >= Fr(1, 2)]
        dlt = [r['q'] - (R[i + 1]['q'] if i + 1 < len(R) else 0) for i, r in enumerate(R)]
        flag = {'HALFLEVEL': max(half) < 0, 'AVG_unif': sum(mg) < 0, 'AVG_delta': mp.fsum(mp.mpf(d) * x for d, x in zip(dlt, mg)) < 0,
                'AVG_size': None, 'ENDS': max(mg[0], mg[-1]) < 0, 'NAIVE_BEST': R[mg.index(max(mg))]['naive'] < 0}[c]
        print('WITNESS', c, sorted(sorted(T) for T in F), 'q=%s' % [str(r['q']) for r in R], 'margins=%s' % [mp.nstr(x, 12) for x in mg],
              'best=%s' % mp.nstr(max(mg), 12), 'confirmed' if flag else ('n/a' if flag is None else 'NOT CONFIRMED'))
