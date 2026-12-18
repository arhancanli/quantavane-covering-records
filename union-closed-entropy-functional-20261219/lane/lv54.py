# UC-54 PROGRAM 1: the LEVEL-DL identity.  For F (any set family; union-closed in the bank), level Z = L_i, X = U - Z,
# G = F|X (trace), k_R = #{T in F : T n X = R} (fiber sizes), nu = k/m (pushforward), u = uniform on G:
#   W(F) - W(G) = (2 q_i - 1) Hc + 2 MI + M,   Hc = H(A_Z | A_X) = E_nu ln k,
#   MI = sum_{j >= i} delta_j I(A_Z ; A_{X - S_j} | A_{S_j - Z}),   M = W_nu(G) - W_u(G)  (measure change),
#   W_mu(G) = 2 * Lovasz-ext of S -> H_mu(B n S) at the mu-marginals  -  H(mu).
# This program computes the three terms from f(S) differences, the margins directly, and the variant statistics.
# usage: lv54.py BANKPARTS(a,i,s,r)  -> stdout summary, uc54/lv54_out.json (smallest examples per category)
import sys, math, random, itertools, json, time
from collections import Counter, defaultdict
import os; HERE = os.path.dirname(os.path.abspath(__file__)) + '/'; sys.path.insert(0, HERE)
sys.path.insert(0, HERE + 'uc47_20261218'); import fac47 as Fm
TOL = 1e-9
def Hpush(F, k, S):  # entropy of T n S under weights k (integers)
    c = Counter(); tot = 0
    for T, w in zip(F, k): c[T & S] += w; tot += w
    return math.log(tot) - sum(v * math.log(v) for v in c.values() if v > 1) / tot
def levels_w(F, k, n):
    cnt = [0] * n
    for T, w in zip(F, k):
        for y in range(n):
            if T >> y & 1: cnt[y] += w
    vals = sorted({c for c in cnt if c > 0}, reverse=True)
    return cnt, [(c, sum(1 << y for y in range(n) if cnt[y] == c)) for c in vals]
def Wgen(F, k, n):  # W_mu with mu = k / sum k on the list F (distinct sets)
    tot = sum(k)
    if len(F) <= 1: return 0.0
    cnt, L = levels_w(F, k, n); I = 0.0; S = 0
    for i, (c, lm) in enumerate(L):
        S |= lm; nx = L[i + 1][0] if i + 1 < len(L) else 0; I += (c - nx) / tot * Hpush(F, k, S)
    U = 0
    for T in F: U |= T
    return 2 * I - Hpush(F, k, U)
def W(F, n): return Wgen(F, [1] * len(F), n)
def trace_w(F, X):
    c = Counter(T & X for T in F); G = sorted(c); return G, [c[R] for R in G]
def analyse(F, n):
    m = len(F); one = [1] * m; cnt, L = levels_w(F, one, n)
    if len(L) < 2: return None
    U = 0
    for T in F: U |= T
    WF = W(F, n); f = lambda S: Hpush(F, one, S)
    pref = []; S = 0
    for c, lm in L: S |= lm; pref.append(S)
    dl = [L[j][0] - (L[j + 1][0] if j + 1 < len(L) else 0) for j in range(len(L))]
    rows = []
    for i, (ci, Z) in enumerate(L):
        X = U & ~Z; G, k = trace_w(F, X); WG = Wgen(G, [1] * len(G), n); Wnu = Wgen(G, k, n)
        Hc = math.log(m) - Hpush(G, k, X); q = ci / m
        MI = sum(dl[j] / m * (f(pref[j]) - f(pref[j] & ~Z) - Hc) for j in range(i, len(L)))
        marg = WF - WG; Mc = Wnu - WG
        rows.append(dict(q=q, Hc=Hc, MI=MI, M=Mc, marg=marg, res=marg - ((2 * q - 1) * Hc + 2 * MI + Mc), size=bin(Z).count('1'), d=dl[i] / m, mp=len(G)))
    pre = [WF - W(sorted({T & ~pref[j] for T in F}), n) for j in range(len(L) - 1)]   # delete prefix S_j, keep suffix
    suf = [WF - W(sorted({T & pref[j] for T in F}), n) for j in range(len(L) - 1)]    # delete suffix, keep prefix S_j
    return dict(m=m, n=bin(U).count('1'), L=len(L), WF=WF, rows=rows, pre=pre, suf=suf)
CATS = ['LEVEL', 'TOP', 'BOT', 'PREFIXDEL', 'SUFFIXDEL', 'CHAIN', 'BLOCKBEST_LEVEL_OR_CHAIN', 'TB', 'TB_MI', 'TB_noMI', 'MTOP', 'MBEST', 'HALFLEVEL',
        'AVG_unif', 'AVG_delta', 'AVG_q', 'AVG_size', 'AVG_q2']
st = dict(fams=0, multi=0, maxres=0.0, minmarg=9e9, minM=9e9, minMbest=9e9, nonUC=0); fail = Counter(); small = {}; worstmarg = None
def rec(cat, F, n, info):
    fail[cat] += 1; key = (len(F), n)
    if cat not in small or key < tuple(small[cat]['key']): small[cat] = dict(key=list(key), F=list(F), n=n, info=info)
def process(F, n, tag):
    global worstmarg
    st['fams'] += 1; a = analyse(F, n)
    if a is None: return
    st['multi'] += 1; R = a['rows']; mg = [r['marg'] for r in R]; best = max(mg); ib = mg.index(best)
    st['maxres'] = max(st['maxres'], max(abs(r['res']) for r in R))
    if best < st['minmarg']: st['minmarg'] = best; worstmarg = (tag, len(F), n, best)
    st['minM'] = min(st['minM'], min(r['M'] for r in R)); st['minMbest'] = min(st['minMbest'], R[ib]['M'])
    info = dict(tag=tag, m=a['m'], L=a['L'], rows=[{k: round(v, 12) for k, v in r.items()} for r in R], pre=[round(v, 12) for v in a['pre']], suf=[round(v, 12) for v in a['suf']])
    if best < -TOL: rec('LEVEL', F, n, info)
    if mg[0] < -TOL: rec('TOP', F, n, info)
    if mg[-1] < -TOL: rec('BOT', F, n, info)
    if max(mg[0], mg[-1]) < -TOL: rec('ENDS', F, n, info)
    tt = [(2 * r['q'] - 1) * r['Hc'] + 2 * r['MI'] for r in R]; Dk = [r['Hc'] - math.log(a['m'] / r['mp']) for r in R]
    for nm, key in (('naive', [(2 * r['q'] - 1) * r['Hc'] + 2 * r['MI'] + d for r, d in zip(R, Dk)]), ('T', tt), ('M', [r['M'] for r in R]),
                    ('minD', [-d for d in Dk]), ('maxmp', [r['mp'] for r in R]), ('minHc', [-r['Hc'] for r in R])):
        if mg[key.index(max(key))] < -TOL: rec('RULE_' + nm, F, n, info)
    if max(a['pre']) < -TOL: rec('PREFIXDEL', F, n, info)
    if max(a['suf']) < -TOL: rec('SUFFIXDEL', F, n, info)
    if max(a['pre'] + a['suf']) < -TOL: rec('CHAIN', F, n, info)
    if max(a['pre'] + a['suf'] + mg) < -TOL: rec('BLOCKBEST_LEVEL_OR_CHAIN', F, n, info)
    if not any((r['q'] >= 0.5 - 1e-12 or r['Hc'] < 1e-12) and r['M'] >= -TOL for r in R): rec('TB', F, n, info)
    if not any((r['q'] >= 0.5 - 1e-12 or r['Hc'] < 1e-12) and r['M'] + 2 * r['MI'] >= -TOL for r in R): rec('TB_MI', F, n, info)
    if not any((2 * r['q'] - 1) * r['Hc'] + r['M'] >= -TOL for r in R): rec('TB_noMI', F, n, info)
    nv = [(2 * r['q'] - 1) * r['Hc'] + 2 * r['MI'] + r['Hc'] - math.log(a['m'] / r['mp']) for r in R]   # 2*T1 - ln(m/m')
    if max(nv) < -TOL: rec('NAIVE', F, n, info)
    if nv[ib] < -TOL: rec('NAIVE_BEST', F, n, info)
    if not any(x >= -TOL and (r['marg'] - x) >= -TOL for x, r in zip(nv, R)): rec('NJ', F, n, info)
    if R[0]['marg'] - nv[0] < -TOL: rec('DJTOP', F, n, info)
    if any(x < -TOL for x in nv): st['naive_neg_rows'] = st.get('naive_neg_rows', 0) + 1
    if R[0]['M'] < -TOL: rec('MTOP', F, n, info)
    if R[ib]['M'] < -TOL: rec('MBEST', F, n, info)
    if not any(r['q'] >= 0.5 - 1e-12 and r['marg'] >= -TOL for r in R): rec('HALFLEVEL', F, n, info)
    for nm, w in (('unif', [1] * len(R)), ('delta', [r['d'] for r in R]), ('q', [r['q'] for r in R]), ('size', [r['size'] for r in R]), ('q2', [r['q'] ** 2 for r in R])):
        if sum(wi * x for wi, x in zip(w, mg)) / sum(w) < -TOL: rec('AVG_' + nm, F, n, info)
def closure(G): return Fm.closure(G)
def cone(G, n): return sorted({0} | {(1 << n) | T for T in G}), n + 1
def up(n, r): return sorted({0} | {T for T in range(1 << n) if bin(T).count('1') >= r})
if __name__ == '__main__':
    P = sys.argv[1]; t0 = time.time(); rng = random.Random(54); print('START lv54', P, time.strftime('%H:%M:%S'), flush=True)
    if 'a' in P:
        for n in range(1, 5): Fm.dfs_all(n, lambda mem, n=n: process(sorted(mem), n, 'all%d' % n) if len(mem) >= 2 else None)
        print('a', dict(st), round(time.time() - t0), flush=True)
    if 'i' in P:
        PM = [[sum(1 << pi[i] for i in range(5) if T >> i & 1) for T in range(32)] for pi in itertools.permutations(range(5))]
        def v5(mem):
            F = tuple(sorted(mem))
            if len(F) < 2 or any(tuple(sorted(pm[T] for T in F)) < F for pm in PM): return
            process(list(F), 5, 'iso5')
        Fm.dfs_all(5, v5); print('i', dict(st), round(time.time() - t0), flush=True)
    if 's' in P:
        for d in range(1, 11): process(*cone(list(range(1 << d)), d), 'K%d' % d)
        for J in (66, 100):
            G, nn = up(8, 5), 8
            for _ in range(J - 1): G, nn = cone(G, nn)
            a_, b_ = nn, nn + 1; process(sorted({0, 1 << a_, 1 << b_} | {(1 << a_) | (1 << b_) | T for T in G}), nn + 2, 'D2J%d' % J)
        G, nn = up(8, 5), 8
        for _ in range(100): G, nn = cone(G, nn)
        process(closure([T | (e << nn) for T in G for e in (0, 1)] + [(1 << (nn - 2)) | (1 << nn)]), nn + 1, 'D3')
        print('s', dict(st), round(time.time() - t0), flush=True)
    if 'r' in P:
        for it in range(int(sys.argv[2]) if len(sys.argv) > 2 else 3000):
            n = rng.randrange(5, 10); F = closure([rng.randrange(1, 1 << n) for _ in range(rng.randrange(2, 8))] + ([0] if rng.random() < .6 else []))
            process(F, n, 'rand'); process(*cone(F, n), 'cone')
            process(sorted({S | (b << n) for S in F for b in (0, 1)}), n + 1, 'xQ1')
            process(closure(F + [rng.randrange(1, 1 << n)]), n, 'add')
            # cyclic (equal-frequency) families, minus a point / plus a set
            k = rng.randrange(5, 10); full = (1 << k) - 1; rot = lambda T: ((T << 1) | (T >> (k - 1))) & full
            gens = []
            for _ in range(rng.randrange(1, 3)):
                T = rng.randrange(1, full);
                for _ in range(k): gens.append(T); T = rot(T)
            C = closure(gens + [0]); x = rng.randrange(k)
            process(sorted({T & ~(1 << x) for T in C}), k, 'cyc-pt'); process(closure(C + [rng.randrange(1, full)]), k, 'cyc+set')
        print('r', dict(st), round(time.time() - t0), flush=True)
    out = dict(st=st, fail=dict(fail), small=small, worst=worstmarg)
    json.dump(out, open(HERE + 'uc54/lv54_%s.json' % P, 'w'))
    print('RESULT lv54 %s fams=%d multi=%d maxres=%.2e minmarg=%.6g at %s fails=%s' % (P, st['fams'], st['multi'], st['maxres'], st['minmarg'], worstmarg, dict(fail)), flush=True)
    for c in sorted(small): print('SMALLEST', c, small[c]['key'], small[c]['info']['tag'], small[c]['F'] if len(small[c]['F']) <= 16 else '...', flush=True)
