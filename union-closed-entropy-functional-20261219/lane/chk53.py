# UC-53 PROGRAM 2 (independent of uc53.py and of uc52lib): exhaustive EQUAL-FREQUENCY union-closed families, n <= 6,
# by the (F0, F1) split recursion; EQ-DL / LEVEL-DL checks with a GREEDY-form Lovasz extension (frozen-free int code).
# Family on [k] = bitmask over the 2^k subsets (bit T set iff T in F). F on [k+1] <-> (F0, F1) families on [k] with
# F0, F1 union-closed and F1 closed under T -> T u A for every A in F0 (stab condition). Counts validated vs A102896.
import sys, math, time, itertools
from collections import Counter
import numpy as np
LUT = np.array([bin(i).count('1') for i in range(256)], dtype=np.uint8)
def popc(a):
    a = a.astype(np.uint64); s = np.zeros(a.shape, np.int64)
    for b in range(8): s += LUT[((a >> np.uint64(8 * b)) & np.uint64(255)).astype(np.int64)]
    return s
def members(M):
    out = []; T = 0
    while M:
        if M & 1: out.append(T)
        M >>= 1; T += 1
    return out
def stab(M, k):
    ms = members(M); s = 0
    for A in range(1 << k):
        if all((M >> (T | A)) & 1 for T in ms): s |= 1 << A
    return s
def fams(k):  # all union-closed families on [k] (incl. empty family), numpy uint64
    if k == 0: return np.array([0, 1], np.uint64)
    prev = fams(k - 1); out = []; sh = np.uint64(1 << (k - 1))
    for F1 in prev.tolist():
        st = np.uint64(stab(F1, k - 1)); F0s = prev[(prev & ~st) == 0]
        out.append(F0s | (np.uint64(F1) << sh))
    return np.concatenate(out)
def cntvec(arr, k):
    cols = []
    for i in range(k):
        sm = 0
        for T in range(1 << k):
            if T >> i & 1: sm |= 1 << T
        cols.append(popc(arr & np.uint64(sm)))
    return np.stack(cols, 1) if cols else np.zeros((len(arr), 0), np.int64)
def eqfams(k, base):  # equal-frequency families on [k+1] with full support, from pairs over [k] (numpy-keyed lookup)
    cv = cntvec(base, k); sz = popc(base)
    W6 = np.array([64 ** i for i in range(k)], np.int64)
    key = (cv * W6).sum(1) if k else np.zeros(len(base), np.int64)
    order = np.argsort(key, kind='stable'); ks = key[order]; bs = base[order]
    out = []; sh = np.uint64(1 << k)
    for F1, c, v in zip(base.tolist(), sz.tolist(), cv.tolist()):
        if c == 0 or min(v, default=c) < 0: continue
        need = sum((c - x) * 64 ** i for i, x in enumerate(v))
        if any(c - x < 0 for x in v): continue
        lo = np.searchsorted(ks, need, 'left'); hi = np.searchsorted(ks, need, 'right')
        if lo == hi: continue
        g = bs[lo:hi]; st = np.uint64(stab(F1, k)); ok = g[(g & ~st) == 0]
        if len(ok): out.append(ok | (np.uint64(F1) << sh))
    return np.concatenate(out) if out else np.zeros(0, np.uint64)
def H(sets, mask, m):
    c = Counter(T & mask for T in sets)
    return math.log(m) - sum(v * math.log(v) for v in c.values() if v > 1) / m
def Wg(sets, n):  # greedy form: I = sum_k p_sigma(k) [f(S_k) - f(S_{k-1})], points sorted by count desc
    m = len(sets)
    if m <= 1: return 0.0
    cnt = [sum(1 for T in sets if T >> y & 1) for y in range(n)]
    order = sorted([y for y in range(n) if cnt[y] > 0], key=lambda y: -cnt[y])
    I = 0.0; S = 0; fp = 0.0
    for y in order:
        S |= 1 << y; f = H(sets, S, m); I += cnt[y] / m * (f - fp); fp = f
    return 2 * I - math.log(m)
def separating(sets, n):
    sig = [tuple(T >> y & 1 for T in sets) for y in range(n)]
    return len(set(sig)) == n
def is_powerset_up_to_twins(sets, n):
    cls = {}
    for y in range(n): cls.setdefault(tuple(T >> y & 1 for T in sets), []).append(y)
    return len(sets) == 2 ** len(cls)
def transitive(sets, n):
    fs = set(sets); orb = {0}
    for perm in itertools.permutations(range(n)):
        if perm[0] in orb: continue
        img = set()
        for T in sets:
            u = 0
            for y in range(n):
                if T >> y & 1: u |= 1 << perm[y]
            img.add(u)
        if img == fs: orb.add(perm[0])
    return len(orb) == n
def dl_sample(path, key, stride):
    Z = np.load(path); A = Z[key]; n = int(key[1:]); ev = fails = sep = 0; mn = 9e9
    for i in range(0, len(A), stride):
        sets = members(int(A[i]))
        if not separating(sets, n): continue
        sep += 1; m = len(sets); WF = Wg(sets, n); best = -9e9
        for x in range(n):
            Fx = sorted({T & ~(1 << x) for T in sets})
            if len(Fx) == m: best = 9e9; break
            best = max(best, WF - Wg(Fx, n))
        if best < 9e9: ev += 1; mn = min(mn, best); fails += best < -1e-12
    print(f'DLSAMPLE {key} stride {stride}: separating {sep}, EQ-DL evaluated {ev}, FAILS {fails}, min margin {mn:.6g}')
if __name__ == '__main__' and sys.argv[1] == 'dl':
    dl_sample(sys.argv[2], sys.argv[3], int(sys.argv[4])); sys.exit()
if __name__ == '__main__':
    t0 = time.time(); NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    A102896 = {1: 2, 2: 7, 3: 61, 4: 2480, 5: 1385552}; allf = {}
    for k in range(0, NMAX):
        allf[k] = fams(k); withE = int((allf[k] & np.uint64(1) == 1).sum())
        print(f'fams k={k}: {len(allf[k])} families, with emptyset {withE}', 'A102896 OK' if A102896.get(k, withE) == withE else 'A102896 MISMATCH', flush=True)
    summ = {}; EQ = {}
    for n in range(1, NMAX + 1):
        eq = eqfams(n - 1, allf[n - 1]); EQ[n] = eq
        if n <= NMAX - 1:  # red/cross-check: direct filter of the full list
            cv = cntvec(allf[n], n); full = allf[n][(cv.min(1) == cv.max(1)) & (cv.min(1) > 0)]
            print(f'  n={n} direct-filter count {len(full)} vs recursion {len(eq)}', 'MATCH' if sorted(full.tolist()) == sorted(eq.tolist()) else 'MISMATCH')
        sz = popc(eq); c = cntvec(eq, n)[:, 0] if len(eq) else np.zeros(0)
        table = {}
        for mm, cc in zip(sz.tolist(), c.tolist()): table[mm] = min(table.get(mm, 99), cc)
        pmin = min(cc / mm for mm, cc in table.items()); half = int((2 * c == sz).sum())
        print(f'EQ n={n}: {len(eq)} families; min p {pmin:.6f}; #(p=1/2) {half}; min c by m: ' + ' '.join(f'{mm}:{table[mm]}' for mm in sorted(table)), flush=True)
        summ[n] = table
    np.save('eq6.npy', EQ[NMAX]) if NMAX >= 6 else None
    np.savez('eq_all.npz', **{f'n{n}': EQ[n] for n in EQ})
    # equality cases, separation, transitivity, EQ-DL
    for n in range(1, NMAX + 1):
        nh = nhp = nsep = nsepE = ntr = nnontr = 0; fails = 0; minmarg = 9e9; worst = None; smallest_nontr = None; dl0 = 0
        for M in EQ[n].tolist():
            sets = members(M); m = len(sets); c = sum(1 for T in sets if T & 1)
            if 2 * c == m:
                nh += 1; nhp += is_powerset_up_to_twins(sets, n)
            if not separating(sets, n): continue
            nsep += 1
            if n <= 5 and 0 in sets:
                if transitive(sets, n): ntr += 1
                else:
                    nnontr += 1
                    if smallest_nontr is None or m < len(smallest_nontr): smallest_nontr = sets
            WF = Wg(sets, n); best = -9e9
            for x in range(n):
                Fx = sorted({T & ~(1 << x) for T in sets})
                if len(Fx) == m: best = 9e9; break  # inessential point: DL by Lemma E
                best = max(best, WF - Wg(Fx, n))
            if best < 9e9:
                dl0 += 1
                if best < minmarg: minmarg, worst = best, sets
            if best < -1e-12: fails += 1
        print(f'n={n}: p=1/2 families {nh} (power set up to twins: {nhp}); separating {nsep}; transitive/non-transitive (sep, with empty, n<=5) {ntr}/{nnontr}; '
              f'EQ-DL evaluated {dl0} (rest inessential), FAILS {fails}, min margin m*{minmarg if dl0 else 0:.6g} '
              f'{"" if worst is None else "at m=%d" % len(worst)}', flush=True)
        if worst is not None and n >= 4: print(f'   worst EQ-DL family n={n}: {worst} (min margin {minmarg:.12f})')
        if smallest_nontr: print(f'   smallest non-transitive separating eq family n={n} m={len(smallest_nontr)}: {smallest_nontr}')
    print(f'RESULT chk53 done {time.time() - t0:.0f}s', flush=True)
