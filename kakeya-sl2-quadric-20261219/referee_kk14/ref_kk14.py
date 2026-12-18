# Referee program for KK-14 (independent of kk14_a.py / kk14_b.mjs). Written from the claim's definitions only.
# Foliated Kakeya in F_q^4: q0 = x1 x2 - x3 x4, l = x1 + x2, leaves Z_s = {q0 + s l^2 = 1}.
# For each projective direction v with l(v) != 0, the unique s with q_s(v) = 0; candidate lines = lines g + F_q v inside Z_s
# (pointwise test). Minimise |union| choosing one candidate line per direction that has one.
# q=3: full exhaustive enumeration of the whole product (meet in the middle over arbitrary halves, numpy popcount).
# q=5: randomised coordinate-descent local search (upper bound only).
import itertools, sys, random, time, json
import numpy as np

def setup(q):
    pts = list(itertools.product(range(q), repeat=4))
    idx = {p: i for i, p in enumerate(pts)}
    q0 = lambda x: (x[0]*x[1] - x[2]*x[3]) % q
    l = lambda x: (x[0] + x[1]) % q
    qs = lambda s, x: (q0(x) + s*l(x)*l(x)) % q
    dirs = []
    for v in pts:
        if any(v):
            f = next(c for c in v if c)
            if f == 1: dirs.append(v)
    out = []
    multi_s = 0
    for v in dirs:
        if l(v) == 0: continue
        S = [s for s in range(q) if qs(s, v) == 0]
        if len(S) != 1: multi_s += 1; continue
        s = S[0]
        lines = set()
        for g in pts:
            if all(qs(s, tuple((g[i] + t*v[i]) % q for i in range(4))) == 1 for t in range(q)):
                lines.add(frozenset(idx[tuple((g[i] + t*v[i]) % q for i in range(4))] for t in range(q)))
        out.append((v, s, sorted(lines, key=sorted)))
    return pts, dirs, out, multi_s

def mask(line):
    m = 0
    for i in line: m |= 1 << i
    return m

def products(cands):
    cur = {0}
    for c in cands:
        cur = {a | b for a in cur for b in c}
    return cur

def to_np(ms, words):
    arr = np.zeros((len(ms), words), dtype=np.uint64)
    for r, m in enumerate(ms):
        for w in range(words):
            arr[r, w] = (m >> (64*w)) & ((1 << 64) - 1)
    return arr

def main():
    res = {}
    t0 = time.time()
    pts, dirs, out, multi = setup(3)
    off = [o for o in out]
    with_lines = [o for o in out if o[2]]
    stats = {}
    for v, s, L in out:
        stats.setdefault(s, []).append(len(L))
    res['q3'] = dict(points=len(pts), dirs=len(dirs), offplane=len(out), multi_s=multi,
                     dirs_with_lines=len(with_lines),
                     lines_per_dir={s: sorted(set(x)) for s, x in stats.items()},
                     dirs_per_leaf={s: len(x) for s, x in stats.items()})
    cands = [[mask(L) for L in o[2]] for o in with_lines]
    total = 1
    for c in cands: total *= len(c)
    # balanced split by product size, arbitrary order
    order = sorted(range(len(cands)), key=lambda i: -len(cands[i]))
    h1, h2, p1, p2 = [], [], 1, 1
    for i in order:
        if p1 <= p2: h1.append(i); p1 *= len(cands[i])
        else: h2.append(i); p2 *= len(cands[i])
    A = sorted(products([cands[i] for i in h1])); B = sorted(products([cands[i] for i in h2]))
    An, Bn = to_np(A, 2), to_np(B, 2)
    best = 10**9; nbest = 0
    for r in range(len(Bn)):
        u = An | Bn[r]
        c = np.bitwise_count(u).sum(axis=1)
        mn = int(c.min())
        if mn < best: best, nbest = mn, int((c == mn).sum())
        elif mn == best: nbest += int((c == mn).sum())
    res['q3'].update(product_total=total, halves=[len(A), len(B)], exact_min=best, distinct_pairs_at_min=nbest)
    # red: sum of per-leaf minima (ignoring overlaps between leaves)
    leafmin = {}
    for s in stats:
        cs = [[mask(L) for L in o[2]] for o in with_lines if o[1] == s]
        leafmin[s] = min(bin(m).count('1') for m in products(cs))
    res['q3'].update(leaf_minima=leafmin, red_sum_leaf_minima=sum(leafmin.values()))
    print('RESULT REF q=3 dirs_with_lines', len(with_lines), 'product', total, 'exact_min', best,
          'leafmin', leafmin, 'red_sum', sum(leafmin.values()), 'secs', round(time.time()-t0, 1))
    # q = 5 local search
    t1 = time.time()
    pts5, dirs5, out5, multi5 = setup(5)
    wl5 = [o for o in out5 if o[2]]
    st5 = {}
    for v, s, L in out5: st5.setdefault(s, []).append(len(L))
    lines5 = [[sorted(L) for L in o[2]] for o in wl5]
    rng = random.Random(20261219)
    bestq5 = 10**9
    budget = float(sys.argv[1]) if len(sys.argv) > 1 else 120
    while time.time() - t1 < budget:
        ch = [rng.randrange(len(c)) for c in lines5]
        cnt = [0]*625
        for d, c in enumerate(lines5):
            for p in c[ch[d]]: cnt[p] += 1
        improved = True
        while improved:
            improved = False
            for d in rng.sample(range(len(lines5)), len(lines5)):
                c = lines5[d]
                for p in c[ch[d]]: cnt[p] -= 1
                costs = [sum(1 for p in L if cnt[p] == 0) for L in c]
                mc = min(costs)
                opts = [i for i, x in enumerate(costs) if x == mc]
                cur_cost = costs[ch[d]]
                new = ch[d] if cur_cost == mc and rng.random() < 0.5 else rng.choice(opts)
                if mc < cur_cost: improved = True
                ch[d] = new
                for p in c[ch[d]]: cnt[p] += 1
        size = sum(1 for x in cnt if x)
        if size < bestq5:
            bestq5 = size
            # verify witness independently
            U = set()
            for d, c in enumerate(lines5): U |= set(c[ch[d]])
            assert len(U) == size
            wit = [[list(pts5[p]) for p in c[ch[d]]] for d, c in enumerate(lines5)]
    # independent re-check of the witness from scratch: every line lies in the leaf of its direction, every direction covered
    q=5; ok=True; seen=set(); U=set()
    for L in wit:
        P=[tuple(x) for x in L]; v=tuple((P[1][i]-P[0][i])%q for i in range(4))
        f=next(c for c in v if c); inv=pow(f,-1,q); v=tuple((c*inv)%q for c in v)
        lv=(v[0]+v[1])%q; s=(-(v[0]*v[1]-v[2]*v[3])*pow(lv*lv,-1,q))%q
        ok &= all(((x[0]*x[1]-x[2]*x[3])+s*(x[0]+x[1])**2)%q==1 for x in P) and len(set(P))==q
        ok &= all(tuple((P[0][i]+t*v[i])%q for i in range(4)) in set(P) for t in range(q))
        seen.add(v); U|=set(P)
    need={o[0] for o in wl5}
    print('RESULT REF q=5 witness_check ok', ok, 'dirs_covered', len(seen & need), 'of', len(need), 'size', len(U))
    json.dump(wit, open('ref_kk14_q5_witness.json','w'))
    res['q5'] = dict(offplane=len(out5), multi_s=multi5, dirs_with_lines=len(wl5),
                     lines_per_dir={s: sorted(set(x)) for s, x in st5.items()},
                     dirs_per_leaf={s: len(x) for s, x in st5.items()}, localsearch_best=bestq5, secs=budget)
    print('RESULT REF q=5 offplane', len(out5), 'dirs_with_lines', len(wl5), 'lines_per_dir', res['q5']['lines_per_dir'],
          'localsearch_best', bestq5)
    json.dump(res, open('ref_kk14_out.json', 'w'), indent=1, default=str)
    print(json.dumps(res['q3'], default=str)[:900])

main()
