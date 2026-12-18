# Referee's own enumeration of equal-frequency (EQ) union-closed families, n <= 6. DFS for n <= 5 (ucw.uc_with_empty),
# then n = 6 as F = F0 u (F1 + point 5) with a count-vector index and an 'allowed absorbers' mask. Own code.
import sys, os, time, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from ucw import uc_with_empty, W, fam_list
t0 = time.time(); P = lambda *a: print(*a, flush=True)
P("START enum_eq")
ALL = {}
for n in range(1, 6):
    L = uc_with_empty(n)
    P("UC with empty n=%d: %d (%.0fs)" % (n, len(L), time.time() - t0))
    s = set(L) | {f & ~1 for f in L if f != 1}
    ALL[n] = np.array(sorted(s), dtype=np.uint64)
def popc(a): return np.bitwise_count(a).astype(np.int64)
def ptmask(n, x): return sum(1 << S for S in range(1 << n) if S >> x & 1)
def eq_full(arr, n):
    cs = np.stack([popc(arr & np.uint64(ptmask(n, x))) for x in range(n)])
    ok = (cs[0] > 0)
    for x in range(1, n): ok &= cs[x] == cs[0]
    return arr[ok], cs[0][ok]
for n in range(1, 6):
    e, c = eq_full(ALL[n], n); P("EQ full-support n=%d: %d" % (n, len(e)))
# n = 6 split
A5 = ALL[5]; F0s = np.concatenate([np.array([0], dtype=np.uint64), A5])
c0 = np.stack([popc(F0s & np.uint64(ptmask(5, x))) for x in range(5)])
key0 = sum(c0[x] * 65 ** x for x in range(5)); order = np.argsort(key0, kind='stable'); key0s = key0[order]; F0s = F0s[order]
F1 = A5; sz = popc(F1); c1 = np.stack([popc(F1 & np.uint64(ptmask(5, x))) for x in range(5)])
tkey = sum((sz - c1[x]) * 65 ** x for x in range(5))
lo = np.searchsorted(key0s, tkey, 'left'); hi = np.searchsorted(key0s, tkey, 'right')
P("pairs to test:", int((hi - lo).sum()))
allowed = np.zeros(len(F1), dtype=np.uint64)
for A in range(32):
    img = np.zeros(len(F1), dtype=np.uint64)
    for B in range(32):
        img |= ((F1 >> np.uint64(B)) & np.uint64(1)) << np.uint64(A | B)
    allowed |= ((img & ~F1) == 0).astype(np.uint64) << np.uint64(A)
res = []
idx = np.nonzero(hi > lo)[0]
for start in range(0, len(idx), 20000):
    ii = idx[start:start + 20000]; cnt = hi[ii] - lo[ii]
    rep = np.repeat(ii, cnt); off = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)
    f0 = F0s[lo[rep] + off]; ok = (f0 & ~allowed[rep]) == 0
    res.append(f0[ok] | (F1[rep][ok] << np.uint64(32)))
EQ6 = np.unique(np.concatenate(res)); P("EQ full-support n=6: %d (%.0fs)" % (len(EQ6), time.time() - t0))
# independent re-validation of every n=6 family: union-closed, EQ
m = popc(EQ6); cs = np.stack([popc(EQ6 & np.uint64(ptmask(6, x))) for x in range(6)])
assert all((cs[x] == cs[0]).all() for x in range(6))
ucok = np.ones(len(EQ6), bool)
for A in range(64):
    hasA = (EQ6 >> np.uint64(A)) & np.uint64(1)
    for B in range(A + 1, 64):
        if (A | B) in (A, B): continue
        both = hasA & ((EQ6 >> np.uint64(B)) & np.uint64(1))
        ucok &= ~((both == 1) & (((EQ6 >> np.uint64(A | B)) & np.uint64(1)) == 0))
P("re-validated union-closed: %d / %d" % (ucok.sum(), len(EQ6)))
c = cs[0]
P("UC-EQ (2c >= m) failures:", int((2 * c < m).sum()))
# S-DOM on ALL n=6 EQ families
szm = [sum(1 << S for S in range(64) if bin(S).count('1') == s) for s in range(7)]
prof = np.stack([popc(EQ6 & np.uint64(szm[s])) for s in range(7)])
bad = np.zeros(len(EQ6), bool)
for t in range(3):
    bad |= prof[:t + 1].sum(0) > prof[6 - t:].sum(0)
P("RESULT S-DOM n=6: failures %d of %d" % (bad.sum(), len(EQ6)))
for n in range(1, 6):
    e, cc = eq_full(ALL[n], n); mm = popc(e)
    pr = np.stack([popc(e & np.uint64(sum(1 << S for S in range(1 << n) if bin(S).count('1') == s))) for s in range(n + 1)])
    b = np.zeros(len(e), bool)
    for t in range((n + 1) // 2):
        b |= pr[:t + 1].sum(0) > pr[n - t:].sum(0)
    P("S-DOM n=%d failures %d of %d; UC-EQ failures %d" % (n, b.sum(), len(e), int((2 * cc < mm).sum())))
# min c table by m
tab = {}
for mv, cv in zip(m.tolist(), c.tolist()): tab[mv] = min(tab.get(mv, 99), cv)
claim = "1:1 2:1 3:2 4:2 5:3 6:4 7:4 8:4 9:6 10:6 11:7 12:7 13:8 14:9 15:8 16:8 17:10 18:11 19:11 20:12 21:12 22:13 23:13 24:14 25:14 26:15 27:15 28:16 29:17 30:17 31:16 32:16 33:19 34:20 35:20 36:20 37:21 38:22 39:23 40:23 41:23 42:24 43:24 44:25 45:26 46:26 47:27 48:27 49:27 50:28 51:28 52:28 53:29 54:30 55:30 56:30 57:31 58:31 63:32 64:32"
cl = {int(a): int(b) for a, b in (t.split(':') for t in claim.split())}
P("min-c table n=6 equals claim:", tab == cl, "| diffs:", {k: (tab.get(k), cl.get(k)) for k in set(tab) | set(cl) if tab.get(k) != cl.get(k)})
half = [mv for mv in tab if 2 * tab[mv] == mv]; P("m with c = m/2:", sorted(half))
# equality cases: power set up to twins
eqi = np.nonzero(2 * c == m)[0]; nonpow = 0
for i in eqi:
    F = fam_list(int(EQ6[i])); cls = {}
    for x in range(6): cls.setdefault(tuple(T >> x & 1 for T in F), []).append(x)
    if len(F) != 2 ** len(cls): nonpow += 1
P("RESULT equality cases n=6: %d families with c = m/2, not power-set-up-to-twins: %d" % (len(eqi), nonpow))
# compare with the lane's eq6.npy / eq_all.npz
try:
    lane = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'uc53', 'eq6.npy'))
    lane = np.unique(lane.astype(np.uint64)); P("lane eq6.npy: %d, identical set to referee's: %s" % (len(lane), np.array_equal(lane, EQ6)))
except Exception as ex: P("lane file compare failed:", repr(ex))
# EQ-DL on 10,000 random separating EQ families (own W)
rng = random.Random(1219); tw = [[sum(1 << S for S in range(64) if (S >> x & 1) != (S >> y & 1)) for y in range(6)] for x in range(6)]
sep = [i for i in rng.sample(range(len(EQ6)), 40000) if all(int(EQ6[i]) & tw[x][y] for x in range(6) for y in range(x + 1, 6)) and m[i] >= 2][:10000]
fails = 0; mins = 9
for i in sep:
    F = fam_list(int(EQ6[i])); w = W(F); best = max(w - W(sorted({T & ~(1 << x) for T in F})) for x in range(6))
    mins = min(mins, best); fails += best < -1e-12
P("RESULT EQ-DL on %d random separating n=6 EQ families: failures %d, min best margin %.6f" % (len(sep), fails, mins))
P("RESULT enum_eq done %.0fs" % (time.time() - t0))
