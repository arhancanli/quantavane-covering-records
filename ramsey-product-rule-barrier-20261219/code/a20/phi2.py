# A-20 Corollary D' (squaring, sigma in D' = (F_0 or Delta_0) and (F_1 or Delta_1)): witnesses for every route combination,
# and exact counts of the sigma classes covered (D' for squaring, FS for the fixed-seed left fold) over all 2^24 sigma.
import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'a19'))
import numpy as np, a19lib as L
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'phi.py')).read()
exec(src[src.index('def log('):src.index('t0 = time.time()')]); exec(src[src.index('def deltas('):src.index('res = []')])     # same definitions as phi.py (program 1 + program 2 evaluators)
t0 = time.time(); rng = np.random.default_rng(7)
def routes(sig):
    f1, f2, m = tables(sig); R = {}
    for e in (0, 1):
        r = []
        if f1[2 * e] == f1[2 * e + 1]: r.append(('F1', 2 * e + f1[2 * e]))
        if f2[2 * e] == f2[2 * e + 1]: r.append(('F2', 2 * e + f2[2 * e]))
        o = 1 - e
        if m[2 * o][2 * o] == m[2 * o + 1][2 * o + 1]: r.append(('D', 2 * e + m[2 * o][2 * o]))
        R[e] = r
    return R
def make(route, K, e):
    kind, st = route
    if kind == 'F1': return np.array([np.concatenate([x, K[e][0]]) for x in K[e]]), st   # X_e x {y0}
    if kind == 'F2': return np.array([np.concatenate([K[e][0], y]) for y in K[e]]), st   # {x0} x Y_e
    return np.array([np.concatenate([x, x]) for x in K[1 - e]]), st                       # diagonal of a (1-e)-clique
done = {}; tries = 0
while len(done) < 6 and tries < 4000:
    tries += 1; sig = int(rng.integers(0, 1 << 24)); R = routes(sig)
    if not R[0] or not R[1]: continue
    key = (R[0][0][0], R[1][0][0])
    if key in done: continue
    T = OPtab(sig); M2, tup2 = level_matrix(4, T); K = {}
    for c in (0, 1): w, W, ex = vt_clique((M2 >> 1) == c, 300000); K[c] = tup2[W]
    X, a = make(R[1][0], K, 1); Y, b = make(R[0][0], K, 0)          # X coarse 1, Y coarse 0
    W5, col = build_SQ(X, a, Y, b, 3); ok = check_mono(W5, T, sig, col, full2=False)
    done[key] = ok
    log('route M_0 via %s, M_1 via %s sigma %d | omega(G_2) >= (%d,%d) | witness in G_5 (N 2^96) size %d colour %d prog1 %s prog2(sample) %s base <= %.4f' % (
        key[0], key[1], sig, len(K[0]), len(K[1]), len(W5), col, ok[0], ok[1], 2 ** (96 / (len(W5) + 1))))
log('SUMMARY route combinations verified: %d/%d %s' % (sum(a and b for a, b in done.values()), len(done), sorted(done)))
# exact class counts over all 2^24 sigma
I = np.arange(1 << 24, dtype=np.int64); bit = lambda k: (I >> k) & 1
cov = np.ones(len(I), bool); fs = np.zeros(len(I), bool)
for e in (0, 1):
    F = (bit(2 * e) == bit(2 * e + 1)) | (bit(4 + 2 * e) == bit(4 + 2 * e + 1)); o = 1 - e
    D = bit(8 + 4 * (2 * o) + 2 * o) == bit(8 + 4 * (2 * o + 1) + 2 * o + 1); cov &= F | D
    fs |= bit(2 * e) == bit(2 * e + 1)
log('COUNT squaring class D\' = %d of %d (= 49/64: %s); fixed-seed class FS (f1 forgets on some class) = %d (= 3/4: %s)' % (
    int(cov.sum()), len(I), int(cov.sum()) * 64 == 49 * len(I), int(fs.sum()), int(fs.sum()) * 4 == 3 * len(I)))
log('RESULT phi2 secs %.0f' % (time.time() - t0))
