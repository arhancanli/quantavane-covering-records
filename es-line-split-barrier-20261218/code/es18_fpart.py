#!/usr/bin/env python3
"""ES-18 program 1 (18 Dec 2026): FPART*(n) by exact-certified column generation.
FPART*(n) for an n-gon-free set S in a FIXED x-order: t*(S) <= 1 where
  t*(S) = min t  s.t.  y_A >= 0 on type sets, sum_{A ni p} y_A >= 1 (all p), sum_{A of type a} y_A <= t (a = 2..n)
        = max z(S) s.t. z >= 0, sum_a max{z(A): A of type a} <= 1          (LP duality)
type a = no a-cup and no (n+2-a)-cap (cup = all consecutive triples counterclockwise, chi = +1).
Certificate: primal y (rational) gives hi = max_a Y_a / min_p cover(p); dual z (rational, exact pricing) gives lo.
Modes:
  bed FILE n [--dirs] [--cert OUT.json]   realised set (first two integer columns); --dirs: every direction (half-turn)
  sig Nmax n [--start N0]                 every n-gon-free signotope on N0..Nmax elements (extension enumeration)
  wcc FILE n                              weighted cups-caps path partition (Thm A) + merging step check
  rnd N n count seed                      random n-gon-free signotopes (random extension), t* each
"""
import sys, json, random, itertools, time
from fractions import Fraction as F
from functools import cmp_to_key
import numpy as np
from scipy.optimize import linprog

# ---------- orientation / signotopes ----------
def orient(p, q, r):
    v = (q[0]-p[0])*(r[1]-p[1]) - (q[1]-p[1])*(r[0]-p[0])
    return (v > 0) - (v < 0)

def chi_from_pts(P):
    N = len(P); C = {}
    for i, j, k in itertools.combinations(range(N), 3):
        o = orient(P[i], P[j], P[k]); assert o != 0, "collinear"
        C[(i, j, k)] = o
    return C

def longest_from(C, N, s, cup=True):
    """L[j] = longest cup (cap) starting at s and ending at j (>= 2 for j > s)."""
    sgn = 1 if cup else -1
    f = {}; L = {}
    for k in range(s+1, N):
        f[(s, k)] = 2
        for j in range(s+1, k):
            best = 0
            for h in range(s, j):
                v = f.get((h, j))
                if v and C[(h, j, k)] == sgn and v+1 > best: best = v+1
            if best: f[(j, k)] = best
        L[k] = max(v for (j, kk), v in f.items() if kk == k)
    return L

def max_gon(C, N, last_only=False):
    g = min(N, 3) if N >= 3 else N
    starts = range(N-1)
    for s in starts:
        Lc = longest_from(C, N, s, True); Lk = longest_from(C, N, s, False)
        ends = [N-1] if last_only else range(s+1, N)
        for j in ends:
            g = max(g, Lc[j] + Lk[j] - 2)
    return g

def extend(C, N):
    """all signotopes on N+1 elements extending C on [0..N-1] (new element N, last)."""
    pairs = [(i, j) for i in range(N) for j in range(i+1, N)]
    s = {}
    def ch(seq):
        return sum(1 for x, y in zip(seq, seq[1:]) if x != y)
    def rec(t):
        if t == len(pairs):
            D = dict(C); D.update({(i, j, N): v for (i, j), v in s.items()}); yield D; return
        i, j = pairs[t]
        for v in (1, -1):
            ok = True
            for h in range(i):
                if ch((C[(h, i, j)], s[(h, i)], s[(h, j)], v)) > 1: ok = False; break
            if ok:
                s[(i, j)] = v; yield from rec(t+1); del s[(i, j)]
    if N < 2:
        yield dict(C); return
    yield from rec(0)

# ---------- type sets: pricing by branch and bound ----------
def price(C, N, a, b, w):
    """max w(A) over A with no a-cup and no b-cap (w >= 0). Returns (value, sorted list)."""
    idx = [k for k in range(N) if w[k] > 0]
    suf = [0]*(len(idx)+1)
    for t in range(len(idx)-1, -1, -1): suf[t] = suf[t+1] + w[idx[t]]
    best = [w[idx[0]] if idx else 0, [idx[0]] if idx else []]
    if a <= 2 or b <= 2:   # singletons only
        if idx: k = max(idx, key=lambda k: w[k]); return w[k], [k]
        return 0, []
    chosen = []; cup = {}; cap = {}
    def dfs(t0, cur):
        if cur > best[0]: best[0] = cur; best[1] = list(chosen)
        for t in range(t0, len(idx)):
            if cur + suf[t] <= best[0]: return
            k = idx[t]; nc = []; ok = True
            for jj, j in enumerate(chosen):
                cu = 2; ca = 2
                for i in chosen[:jj]:
                    if C[(i, j, k)] > 0:
                        v = cup[(i, j)] + 1
                        if v > cu: cu = v
                    else:
                        v = cap[(i, j)] + 1
                        if v > ca: ca = v
                if cu >= a or ca >= b: ok = False; break
                nc.append((j, cu, ca))
            if not ok: continue
            for j, cu, ca in nc: cup[(j, k)] = cu; cap[(j, k)] = ca
            chosen.append(k); dfs(t+1, cur + w[k]); chosen.pop()
            for j, cu, ca in nc: del cup[(j, k)]; del cap[(j, k)]
    dfs(0, 0)
    return best[0], best[1]

def is_type(C, A, a, b):
    """brute force (independent of price): no a-cup, no b-cap among sorted A."""
    A = sorted(A)
    for m, sg in ((a, 1), (b, -1)):
        if len(A) >= m:
            for X in itertools.combinations(A, m):
                if all(C[(X[i], X[i+1], X[i+2])] == sg for i in range(m-2)): return False
    return True

def rat(x, D):
    return F(x).limit_denominator(D) if x > 0 else F(0)

def tstar(C, N, n, exact=True, maxit=2000):
    types = list(range(2, n+1)); T = len(types)
    cols = [(a, (p,)) for a in types for p in range(N)]; seen = set(cols)
    it = 0
    while True:
        it += 1
        nv = len(cols) + 1
        Aub = np.zeros((N + T, nv)); bub = np.zeros(N + T)
        for c, (a, A) in enumerate(cols):
            for p in A: Aub[p, c] = -1
            Aub[N + a - 2, c] = 1
        Aub[:N, -1] = 0; bub[:N] = -1; Aub[N:, -1] = -1
        obj = np.zeros(nv); obj[-1] = 1
        r = linprog(obj, A_ub=Aub, b_ub=bub, bounds=(0, None), method='highs')
        assert r.status == 0, r.message
        z = np.maximum(-r.ineqlin.marginals[:N], 0); u = np.maximum(-r.ineqlin.marginals[N:], 0)
        added = 0
        for a in types:
            val, A = price(C, N, a, n+2-a, list(z))
            if val > u[a-2] + 1e-9 and (a, tuple(A)) not in seen:
                cols.append((a, tuple(A))); seen.add((a, tuple(A))); added += 1
        if not added or it >= maxit: break
    tf = r.fun
    if not exact: return tf, None
    # exact certificate
    y = r.x[:-1]; best = None
    for D in (1, 2, 4, 6, 12, 24, 60, 120, 360, 720, 2520, 5040, 27720, 10**6, 10**9):
        yr = [rat(v, D) for v in y]
        cov = [F(0)]*N; Y = {a: F(0) for a in types}
        for c, (a, A) in enumerate(cols):
            if yr[c]:
                Y[a] += yr[c]
                for p in A: cov[p] += yr[c]
        if min(cov) <= 0: continue
        hi = max(Y.values()) / min(cov)
        if best is None or hi < best[0]: best = (hi, D, yr)
        if hi <= F(tf).limit_denominator(10**4): break
    hi, D, yr = best
    zr = [rat(v, 10**6) for v in z]
    M = sum(price(C, N, a, n+2-a, zr)[0] for a in types)
    lo = sum(zr) / M if M else F(0)
    cert = [(a, list(A), str(yr[c])) for c, (a, A) in enumerate(cols) if yr[c]]
    return tf, dict(lo=lo, hi=hi, it=it, ncols=len(cols), cert=cert, z=[str(v) for v in zr])

# ---------- realised sets ----------
def load(fn):
    P = []
    for l in open(fn):
        t = l.split()
        if len(t) >= 2 and not l.startswith('#'): P.append((int(t[0]), int(t[1])))
    return P

def orders(P):
    """one point order per combinatorially distinct direction in a half-turn (d strictly between critical normals)."""
    N = len(P); nor = set()
    for i in range(N):
        for j in range(i+1, N):
            dx, dy = P[j][0]-P[i][0], P[j][1]-P[i][1]
            nx, ny = -dy, dx
            if ny < 0 or (ny == 0 and nx < 0): nx, ny = -nx, -ny
            from math import gcd
            g = gcd(abs(nx), abs(ny)); nor.add((nx//g, ny//g))
    def cmp(u, v):
        c = u[0]*v[1] - u[1]*v[0]
        return -1 if c > 0 else (1 if c < 0 else 0)
    L = sorted(nor, key=cmp_to_key(cmp))
    dirs = [(L[t][0]+L[t+1][0], L[t][1]+L[t+1][1]) for t in range(len(L)-1)] + [(L[-1][0] - L[0][0], L[-1][1] - L[0][1])]
    out = []
    for d in dirs:
        key = [d[0]*x + d[1]*y for x, y in P]
        assert len(set(key)) == N
        o = sorted(range(N), key=lambda i: key[i]); out.append((d, o))
    return out

def rotated_chi(P, order, d):
    """chi in the order of projection onto d: frame (d, d_perp) is a proper rotation*scale, so chi = orient."""
    Q = [P[i] for i in order]
    return chi_from_pts(Q)

def wcc(Pidx, C, k, l, s):
    """Thm A path partition: returns list of (a, b, piece) with a + b = s; pieces have no a-cup, no b-cap."""
    if not Pidx: return []
    if k + l == s or k <= 2 or l <= 2:
        return [(k, l, Pidx)]
    # R = right endpoints of (k-1)-cups inside Pidx
    sub = sorted(Pidx); m = len(sub); f = {}; R = set()
    for t3 in range(m):
        for t2 in range(t3):
            best = 2
            for t1 in range(t2):
                v = f.get((t1, t2))
                if v and C[(sub[t1], sub[t2], sub[t3])] > 0 and v+1 > best: best = v+1
            f[(t2, t3)] = best
            if best >= k-1: R.add(sub[t3])
    if k-1 <= 2: R = set(sub[1:]) if m >= 2 else set()   # every non-leftmost point ends a 2-cup
    rest = [p for p in sub if p not in R]
    return wcc(rest, C, k-1, l, s) + wcc(sorted(R), C, k, l-1, s)

if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'bed':
        fn, n = sys.argv[2], int(sys.argv[3]); P = sorted(load(fn)); N = len(P)
        C = chi_from_pts(P); g = max_gon(C, N)
        print(f"bed {fn.split('/')[-1]} N={N} n={n} max_gon={g}", flush=True)
        t0 = time.time(); tf, cr = tstar(C, N, n)
        print(f"RESULT es18_bed {fn.split('/')[-1]} n={n} xorder t*={tf:.9f} lo={float(cr['lo']):.9f} hi={cr['hi']} "
              f"cols={cr['ncols']} it={cr['it']} FPART*={'HOLDS' if cr['hi'] <= 1 else ('FAILS' if cr['lo'] > 1 else 'OPEN')} {time.time()-t0:.0f}s", flush=True)
        if '--cert' in sys.argv:
            json.dump(dict(file=fn, n=n, points=P, hi=str(cr['hi']), lo=str(cr['lo']), cert=cr['cert'], z=cr['z']),
                      open(sys.argv[sys.argv.index('--cert')+1], 'w'))
        if '--dirs' in sys.argv:
            worst = None; cnt = 0; fails = 0
            for d, o in orders(P):
                Cd = rotated_chi(P, o, d); tf, cr = tstar(Cd, N, n); cnt += 1
                if cr['hi'] > 1: fails += 1
                if worst is None or cr['lo'] > worst[0]: worst = (cr['lo'], cr['hi'], d)
            print(f"RESULT es18_dirs {fn.split('/')[-1]} n={n} directions={cnt} FPART*_fail_dirs={fails} max_lo={float(worst[0]):.9f} "
                  f"hi_there={worst[1]} at d={worst[2]}", flush=True)
    elif mode == 'sig':
        Nmax, n = int(sys.argv[2]), int(sys.argv[3]); N0 = int(sys.argv[sys.argv.index('--start')+1]) if '--start' in sys.argv else 3
        level = [{}]   # signotope on 2 elements: no triples
        for N in range(2, Nmax):
            nxt = []; tot = 0; worst = (F(0), None); bad = 0; lp = 0; nfree = 0
            for C in level:
                for D in extend(C, N):
                    tot += 1
                    if max_gon(D, N+1, last_only=True) >= n: continue
                    nfree += 1
                    if N+1 < Nmax: nxt.append(D)   # last level is not stored (memory)
                    if N+1 >= N0:
                        tf, cr = tstar(D, N+1, n); lp += 1
                        if cr['hi'] > 1: bad += 1
                        if cr['hi'] > worst[0]: worst = (cr['hi'], cr['lo'])
            level = nxt
            print(f"RESULT es18_sig N={N+1} n={n} extensions={tot} {n}-gon-free={nfree} lp={lp} FPART*_fail={bad} "
                  f"max_t*_hi={worst[0]} (lo {worst[1]}) min_slack={1-worst[0]}", flush=True)
    elif mode == 'wcc':
        fn, n = sys.argv[2], int(sys.argv[3]); P = sorted(load(fn)); N = len(P); C = chi_from_pts(P)
        pieces = wcc(list(range(N)), C, n, n, n+2)
        okp = all(is_type(C, A, a, b) for a, b, A in pieces)
        mult = {}
        for a, b, A in pieces: mult.setdefault(a, []).append(A)
        print(f"wcc {fn.split('/')[-1]} N={N} n={n}: pieces={len(pieces)} all_typed={okp} sizes by a: " +
              " ".join(f"a={a}:{[len(A) for A in L]}" for a, L in sorted(mult.items())))
        bads = []
        for a, L in sorted(mult.items()):
            Mg = sorted(set().union(*map(set, L)))
            if not is_type(C, Mg, a, n+2-a):
                for m, sg, nm in ((a, 1, 'cup'), (n+2-a, -1, 'cap')):
                    for X in itertools.combinations(Mg, m):
                        if all(C[(X[i], X[i+1], X[i+2])] == sg for i in range(m-2)): bads.append((a, nm, m, X)); break
        print(f"RESULT es18_wcc {fn.split('/')[-1]} n={n} pieces={len(pieces)} typed={okp} merge_failures={len(bads)} first={bads[:3]}")
    elif mode == 'rnd':
        N, n, cnt, seed = map(int, sys.argv[2:6]); rng = random.Random(seed); worst = F(0); done = 0; bad = 0
        while done < cnt:
            C = {}; ok = True
            for M in range(2, N):
                exts = []
                for D in extend(C, M):
                    exts.append(D)
                    if len(exts) >= 64: break
                rng.shuffle(exts); C = None
                for D in exts:
                    if max_gon(D, M+1, last_only=True) < n: C = D; break
                if C is None: ok = False; break
            if not ok: continue
            tf, cr = tstar(C, N, n); done += 1
            if cr['hi'] > 1: bad += 1
            worst = max(worst, cr['hi'])
        print(f"RESULT es18_rnd N={N} n={n} samples={done} FPART*_fail={bad} max_t*_hi={worst} min_slack={1-worst}", flush=True)
