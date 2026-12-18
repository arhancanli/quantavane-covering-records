# UC-47 factory (program 1). Grammar of candidate statements, each implying Frankl with constant kappa:
#   Phi_{e,r}(G) = Lovasz integral sum_k (q_k - q_{k+1}) E_e(A n top_k),  q = p^r * pmax^(1-r)  (q_max = p_max, so Phi <= p_max ln m)
#   e in {Sh, R2, Rinf, Hart} (Shannon, Renyi-2, min-entropy, Hartley = ln|trace|); r in RS (r = 0 is Frankl itself, r = 1 Sh is OW)
#   ops: DIRECT Phi >= kappa ln m; SPLIT(x) slack(F) >= m1/m slack(F1) + m0/m slack(F0); DL(x) slack(F) >= slack(F|U-x);
#        EITHER(x) = SPLIT(x) or DL(x)      (slack = Phi - kappa ln m; every inductive op for all F => DIRECT by induction)
#   rules (which x): EXIST, or argmax/argmin of 10 scores (ties: any tied x).
# modes: small NMAX OUT | dfs5 WORKER NWORK OUT | rand SEED SECS NMIN NMAX OUT ; merge OUT files...
import sys, math, json, time, random
import numpy as np
RS = [0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0]; ES = ['Sh', 'R2', 'Rinf', 'Hart']; KS = [0.5, 0.45, 0.40]
OPS = ['DIRECT', 'SPLIT', 'DL', 'EITHER']
SC = ['p', 'trace', 'doubles', 'irrdeg', 'minsize', 'wdec', 'Hcond', 'Irest', 'dphi', 'index']
AW = ['unif', 'p', 'q1mp', 'hp', 'doubles', 'trace', 'Irest', 'wdec']
RULES = ['EXIST'] + ['max_' + s for s in SC] + ['min_' + s for s in SC] + ['avg_' + a for a in AW]
NE, NR, NK, NO, NU = 4, 8, 3, 4, len(RULES)
K = np.array(KS); LN2 = math.log(2); TOL = 1e-9
memo = {}
def phi(F, n):
    key = tuple(F); v = memo.get(key)
    if v is not None: return v
    m = len(F)
    if len(memo) > 150000: memo.clear()
    if m <= 1:
        v = np.zeros(NE * NR); memo[key] = v; return v
    c = [0] * n
    for S in F:
        for x in range(n):
            if S >> x & 1: c[x] += 1
    order = sorted(range(n), key=lambda x: -c[x]); E = np.zeros((n, NE)); T = 0; p = np.zeros(n)
    for k, x in enumerate(order):
        if c[x] == 0: break
        T |= 1 << x; d = {}
        for S in F:
            t = S & T; d[t] = d.get(t, 0) + 1
        sh = 0.0; s2 = 0; mx = 0
        for cc in d.values():
            sh -= cc * math.log(cc / m); s2 += cc * cc; mx = max(mx, cc)
        E[k] = (sh / m, -math.log(s2 / (m * m)), -math.log(mx / m), math.log(len(d))); p[k] = c[x] / m
    pm = p[0]; q = np.zeros((NR, n))
    if pm > 0:
        pos = p > 0
        for i, r in enumerate(RS): q[i, pos] = pm if r == 0 else p[pos] ** r * pm ** (1 - r)
    dq = q - np.concatenate([q[:, 1:], np.zeros((NR, 1))], axis=1)
    v = (dq @ E).T.flatten(); memo[key] = v; return v          # index e*NR + r
def hb(p): return 0.0 if p <= 0 or p >= 1 else -p * math.log(p) - (1 - p) * math.log(1 - p)
def evaluate(F, n):
    m = len(F); lnm = math.log(m); PF = phi(F, n); base = PF[:, None] - K[None, :] * lnm
    c = [sum(1 for S in F if S >> x & 1) for x in range(n)]
    Sm = np.full((NE * NR, NK, n), -np.inf); Dm = np.full((NE * NR, NK, n), -np.inf)
    sc = np.full((len(SC), n), np.nan)
    Fs = set(F); irr = [S for S in F if (lambda u: u != S)(sum_or([T for T in F if T != S and T & S == T]))]
    order = sorted(range(n), key=lambda x: -c[x]); pos = {x: i for i, x in enumerate(order)}
    # Shannon chain weights in decreasing order (Sh index e=0, r irrelevant: recompute directly)
    Hk = [0.0]; T = 0
    for x in order:
        T |= 1 << x; d = {}
        for S in F: d[S & T] = d.get(S & T, 0) + 1
        Hk.append(-sum(cc / m * math.log(cc / m) for cc in d.values()))
    for x in range(n):
        b = 1 << x; Fp = sorted({S & ~b for S in F}); mp = len(Fp); N = m - mp
        a = phi(Fp, n); Dm[:, :, x] = base - (a[:, None] - K[None, :] * math.log(mp))
        px = c[x] / m; Hc = 2 * N * LN2 / m; ms = [bin(S).count('1') for S in F if S & b]
        sc[:, x] = [px, mp, N, sum(1 for S in irr if S & b), min(ms) if ms else 99, Hk[pos[x] + 1] - Hk[pos[x]],
                    Hc, hb(px) - Hc, np.nan, -x]
        if 0 < c[x] < m:
            F1 = sorted({S & ~b for S in F if S & b}); F0 = [S for S in F if not S & b]; m1, m0 = len(F1), len(F0)
            a1, a0 = phi(F1, n), phi(F0, n)
            Sm[:, :, x] = base - m1 / m * (a1[:, None] - K[None, :] * math.log(m1)) - m0 / m * (a0[:, None] - K[None, :] * math.log(m0))
            sc[8, x] = a1[4] - a0[4]
    out = np.full((NE * NR, NK, NO, NU), -np.inf); out[:, :, 0, :] = base[:, :, None]
    validS = np.array([0 < c[x] < m for x in range(n)]); validD = np.ones(n, bool)
    Em = np.maximum(Sm, Dm)
    for oi, (M, val) in enumerate([(Sm, validS), (Dm, validD), (Em, validD)], start=1):
        for ri, rule in enumerate(RULES):
            if rule[:4] == 'avg_':
                a = rule[4:]; px = sc[0]
                wt = {'unif': np.ones(n), 'p': px, 'q1mp': 1 - px, 'hp': np.array([hb(t) for t in px]), 'doubles': sc[2],
                      'trace': sc[1], 'Irest': np.maximum(sc[7], 0), 'wdec': np.maximum(sc[5], 0)}[a] * val
                if wt.sum() <= 1e-15: wt = val.astype(float)
                out[:, :, oi, ri] = (M[:, :, val] * wt[val]).sum(axis=2) / wt[val].sum(); continue
            if rule == 'EXIST': sel = val
            else:
                s = sc[SC.index(rule[4:])].copy(); s[~val] = np.nan
                if np.all(np.isnan(s)): sel = val
                else:
                    t = np.nanmax(s) if rule[:3] == 'max' else np.nanmin(s)
                    sel = val & (np.abs(np.nan_to_num(s, nan=1e18) - t) <= 1e-12)
            out[:, :, oi, ri] = np.max(M[:, :, sel], axis=2)
    return out / lnm
def sum_or(L):
    u = 0
    for T in L: u |= T
    return u
class Acc:
    def __init__(s):
        s.viol = np.zeros((NE * NR, NK, NO, NU), np.int64); s.mn = np.full((NE * NR, NK, NO, NU), np.inf)
        s.ties = np.zeros((NE * NR, NK, NO, NU), np.int64); s.cex = {}; s.fams = 0
    def add(s, F, n):
        if len(F) < 2: return
        o = evaluate(F, n); s.fams += 1; bad = o < -TOL; s.viol += bad; s.ties += (np.abs(o) <= TOL)
        s.mn = np.minimum(s.mn, np.where(np.abs(o) <= TOL, np.inf, o))
        if bad.any() and len(s.cex) < 20000:
            for idx in zip(*np.nonzero(bad)):
                k = '%d,%d,%d,%d' % idx
                if k not in s.cex: s.cex[k] = [n, list(F)]
    def dump(s, path, extra):
        json.dump({'viol': s.viol.tolist(), 'mn': np.where(np.isinf(s.mn), 9.0, s.mn).tolist(), 'ties': s.ties.tolist(),
                   'cex': s.cex, 'fams': s.fams, 'extra': extra}, open(path, 'w'))
def dfs_all(n, visit):
    full = (1 << n) - 1; masks = list(range(full, -1, -1))
    def rec(k, M, mem):
        if k == len(masks): visit(mem); return
        rec(k + 1, M, mem); A = masks[k]
        for T in mem:
            if not (M >> (A | T)) & 1: return
        mem.append(A); rec(k + 1, M | (1 << A), mem); mem.pop()
    rec(0, 0, [])
def closure(G):
    F = set(G); fr = list(F)
    while fr:
        new = []
        for A in fr:
            for B in list(F):
                u = A | B
                if u not in F: F.add(u); new.append(u)
        fr = new
    return sorted(F)
if __name__ == '__main__':
    mode = sys.argv[1]; t0 = time.time(); acc = Acc()
    print('START fac47 %s %s' % (' '.join(sys.argv[1:]), time.strftime('%Y-%m-%d %H:%M:%S')), flush=True)
    if mode == 'small':
        for n in range(1, int(sys.argv[2]) + 1): dfs_all(n, lambda mem: acc.add(sorted(mem), n))
        out = sys.argv[3]
    elif mode == 'dfs5':
        w, P, out = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; cnt = [0]
        def vis(mem):
            cnt[0] += 1
            if cnt[0] % P == w: acc.add(sorted(mem), 5)
            if cnt[0] % 200000 == 0: print('progress', cnt[0], acc.fams, round(time.time() - t0), flush=True)
        dfs_all(5, vis)
    elif mode == 'iso5':                                   # n = 5 exhaustive up to isomorphism (lex-min representative)
        import itertools
        w, P, out = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; cnt = [0, 0]
        PM = [[sum(1 << pi[i] for i in range(5) if S >> i & 1) for S in range(32)] for pi in itertools.permutations(range(5))]
        def vis(mem):
            cnt[0] += 1
            if cnt[0] % P != w or len(mem) < 2: return
            F = tuple(sorted(mem))
            for pm in PM:
                if tuple(sorted(pm[S] for S in F)) < F: return
            cnt[1] += 1; acc.add(list(F), 5)
            if cnt[1] % 2000 == 0: print('progress leaves', cnt[0], 'reps', cnt[1], round(time.time() - t0), flush=True)
        dfs_all(5, vis); print('reps', cnt[1], 'leaves', cnt[0], flush=True)
    elif mode == 'rand':
        seed, secs, a, b, out = int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
        R = random.Random(seed)
        while time.time() - t0 < secs:
            n = R.randint(a, b); k = R.randint(2, 2 * n + 2)
            G = [R.getrandbits(n) & R.getrandbits(n) if R.random() < .5 else R.getrandbits(n) for _ in range(k)]
            if R.random() < .5: G.append(0)
            acc.add(closure(G), n)
    acc.dump(out, sys.argv[1:])
    print('RESULT fac47 %s fams %d violated_cands %d secs %d' % (mode, acc.fams, int((acc.viol > 0).sum()), time.time() - t0), flush=True)
