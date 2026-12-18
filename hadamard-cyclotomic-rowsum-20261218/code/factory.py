# C-1 factory (D4 Abel, BOSS C), 18 Dec 2026. Program 1.
# Templates: four +-1 sequences of length p, each constant on {0} and on every coset of the index-e subgroup H_e of F_p^*
# (cyclotomic classes of order e, e | p-1, 2 <= e <= 12). A template = (e, four sign vectors in {+-1}^(e+1)).
# Test: Goethals-Seidel condition sum_i PAF_i(d) = 0 for all d != 0 (PAF is constant on classes, so e equations).
# Exact meet-in-the-middle: unique PAF vectors, linear int64 hash of pair sums (wraparound arithmetic is linear mod 2^64),
# every hash match re-checked in exact integers. Witness per (p,e) written to survivors.jsonl.
# Usage: python -I factory.py PMAX EMAX out_dir
import sys, json, time, math
import numpy as np

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]

def prim_root(p):
    m, fs, d = p - 1, [], 2
    while d * d <= m:
        if m % d == 0:
            fs.append(d)
            while m % d == 0: m //= d
        d += 1
    if m > 1: fs.append(m)
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in fs): return g
    return 1

def run(p, e, rng):
    g = prim_root(p)
    ind = np.full(p, -1, dtype=np.int64); x = 1
    for u in range(p - 1):
        ind[x] = u % e; x = x * g % p
    N = 1 << (e + 1)
    ms = np.arange(N, dtype=np.int64)
    bits = ((ms[:, None] >> np.arange(e + 1)[None, :]) & 1).astype(np.int8)
    S = (1 - 2 * bits).astype(np.int8)          # S[m,0] = value at 0, S[m,1+j] = value on class j
    col = np.where(ind < 0, 0, ind + 1)
    A = S[:, col].astype(np.int32)              # N x p sequences
    P = np.empty((N, e), dtype=np.int64)
    xs = np.arange(p)
    for t in range(e):
        d = pow(g, t, p)
        P[:, t] = (A * A[:, (xs + d) % p]).sum(axis=1)
    f = (p - 1) // e
    rs2 = p + f * P.sum(axis=1)                 # row sum squared
    keep = rs2 <= 4 * p - 3
    U, first, cnt = np.unique(P[keep], axis=0, return_index=True, return_counts=True)
    idx_keep = np.nonzero(keep)[0][first]
    u = len(U)
    res = dict(p=p, e=e, g=g, N=N, kept=int(keep.sum()), uniq=u, solutions=0, witness=None)
    if u == 0: return res
    w = rng.integers(1, 2 ** 62, size=e, dtype=np.int64)
    with np.errstate(over='ignore'):
        h = (U * w[None, :]).sum(axis=1)
        I, J = np.triu_indices(u)
        K = h[I] + h[J]
    order = np.argsort(K, kind='stable'); Ks = K[order]
    with np.errstate(over='ignore'):
        neg = -Ks
    lo = np.searchsorted(Ks, neg, 'left'); hi = np.searchsorted(Ks, neg, 'right')
    hits = np.nonzero(hi > lo)[0]
    nsol = 0; wit = None
    for a in hits:
        ia, ja = I[order[a]], J[order[a]]
        for b in range(lo[a], hi[a]):
            ib, jb = I[order[b]], J[order[b]]
            if np.all(U[ia] + U[ja] + U[ib] + U[jb] == 0):   # exact re-check
                nsol += 1
                if wit is None:
                    wit = [int(ms[idx_keep[k]]) for k in (ia, ja, ib, jb)]
    res['solutions'] = nsol  # ordered (pair,pair) matches over unique PAF classes
    if wit is not None:
        res['witness'] = wit
        res['witness_signs'] = [[int(v) for v in S[m]] for m in wit]
    return res

if __name__ == '__main__':
    PMAX, EMAX, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = np.random.default_rng(20261218)
    t0 = time.time(); print('START factory D4-C pmax=%d emax=%d' % (PMAX, EMAX), flush=True)
    gen = 0; surv = 0; covered = {}; viol = 0
    with open(out + '/survivors.jsonl', 'w') as fo:
        for p in primes_upto(PMAX):
            if p < 5: continue
            for e in range(2, EMAX + 1):
                if (p - 1) % e: continue
                r = run(p, e, rng)
                gen += (1 << (e + 1)) ** 4
                if r['solutions']:
                    surv += 1; covered.setdefault(p, []).append(e)
                    if p > 4 * e * e + 2 * e + 1: viol += 1
                    fo.write(json.dumps(r) + '\n')
                print('p=%d e=%d kept=%d uniq=%d sol=%d' % (p, e, r['kept'], r['uniq'], r['solutions']), flush=True)
    c3 = sorted(q for q in covered if q % 4 == 3); c1 = sorted(q for q in covered if q % 4 == 1)
    print('COVERED p=3mod4:', c3); print('COVERED p=1mod4:', c1)
    print('RS-bound violations (p > 4e^2+2e+1):', viol)
    print('RESULT factory D4-C generated=%d survivors=%d (ordered sign-vector quadruples tested over all (p,e); survivors = (p,e) with >=1 exact GS quadruple) covered3=%d covered1=%d rs_viol=%d secs=%.0f'
          % (gen, surv, len(c3), len(c1), viol, time.time() - t0), flush=True)
