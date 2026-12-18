"""Referee (18 Dec 2026 evening): Abel A (LP2, LPq) and Abel C (GS witnesses, Lemma RS) checks, own code."""
import sys, json, itertools as it, random
import numpy as np
out = []
R_, B_ = 0, 1
# ---------------- LP2 over 256 rules
types = [('E', R_), ('E', B_), (R_, 'E'), (B_, 'E'), (R_, R_), (R_, B_), (B_, R_), (B_, B_)]
def templates(F):
    phi = {b: F[('E', b)] for b in (R_, B_)}; psi = {a: F[(a, 'E')] for a in (R_, B_)}
    M = {(a, b): F[(a, b)] for a in (R_, B_) for b in (R_, B_)}
    T = set()
    if phi[R_] == phi[B_]: T.add('K0x')
    if psi[R_] == psi[B_]: T.add('K0y')
    for a in (R_, B_):
        for b in (R_, B_):
            if phi[b] == psi[a] == M[(a, b)]: T.add(('K1', a, b))
            if M[(a, R_)] == M[(a, B_)] == phi[b]: T.add(('K2x', a, b))
            if M[(R_, b)] == M[(B_, b)] == psi[a]: T.add(('K2y', a, b))
    return T
rules = [dict(zip(types, bits)) for bits in it.product((R_, B_), repeat=8)]
killed = sum(1 for F in rules if templates(F))
needK1 = sum(1 for F in rules if not {t for t in templates(F) if not (isinstance(t, tuple) and t[0] == 'K1')})
needK2 = sum(1 for F in rules if not {t for t in templates(F) if not (isinstance(t, tuple) and t[0] in ('K2x', 'K2y'))})
out.append(f"LP2 symbolic: rules=256 killed={killed} survive_without_K1={needK1} survive_without_K2={needK2}")

# exact product omega vs Lambda on random seeds
def rand_col(n, rng):
    c = {}
    for i, j in it.combinations(range(n), 2): c[(i, j)] = c[(j, i)] = rng.randint(0, 1)
    return c
def max_clique(adj, n):  # adj: list of bitmasks
    best = 0
    def rec(P, size):
        nonlocal best
        if P == 0:
            best = max(best, size); return
        if size + bin(P).count('1') <= best: return
        while P:
            if size + bin(P).count('1') <= best: return
            v = P.bit_length() - 1; P &= ~(1 << v)
            rec(P & adj[v], size + 1)
    rec((1 << n) - 1, 0); return best
def cliques(n, c, col, t):
    return [S for S in it.combinations(range(n), t) if all(c[(i, j)] == col for i, j in it.combinations(S, 2))]
def omega_col(n, c, col):
    adj = [sum(1 << j for j in range(n) if j != i and c[(i, j)] == col) for i in range(n)]
    return max_clique(adj, n)
def packing(n, c, col, s):
    if s <= 0: return n
    for t in range(n, 0, -1):
        cl = [frozenset(S) for S in cliques(n, c, col, t)] if t > 1 else [frozenset([i]) for i in range(n)]
        def dfs(start, used, k):
            if k == s: return True
            for i in range(start, len(cl)):
                if not (cl[i] & used) and dfs(i + 1, used | cl[i], k + 1): return True
            return False
        if dfs(0, frozenset(), 0): return t
    return 0
rng = random.Random(18)
viol = 0; tested = 0; tight = 0
for (n1, n2) in [(6, 7), (7, 6), (7, 7)]:
    c1, c2 = rand_col(n1, rng), rand_col(n2, rng)
    w1 = {a: omega_col(n1, c1, a) for a in (R_, B_)}; w2 = {b: omega_col(n2, c2, b) for b in (R_, B_)}
    Lam = min([n1, n2] + [w1[a] * w2[b] for a in (R_, B_) for b in (R_, B_)]
              + [w1[a] * packing(n2, c2, b, w1[a]) for a in (R_, B_) for b in (R_, B_)]
              + [packing(n1, c1, a, w2[b]) * w2[b] for a in (R_, B_) for b in (R_, B_)])
    V = [(x, y) for x in range(n1) for y in range(n2)]; N = len(V)
    for F in rules:
        def col(u, v):
            r1 = 'E' if u[0] == v[0] else c1[(u[0], v[0])]; r2 = 'E' if u[1] == v[1] else c2[(u[1], v[1])]
            return F[(r1, r2)]
        cm = [[col(V[i], V[j]) if i != j else -1 for j in range(N)] for i in range(N)]
        om = max(max_clique([sum(1 << j for j in range(N) if cm[i][j] == a) for i in range(N)], N) for a in (R_, B_))
        tested += 1
        if om < Lam: viol += 1
        if om == Lam: tight += 1
out.append(f"LP2 exact products: seeds 6x7,7x6,7x7, rules x seeds={tested} violations(omega<Lambda)={viol} tight={tight}")

# ---------------- LPq classification counts (vectorised, chunked)
def lpq_survivors(q1, q2):
    nb = q2 + q1 + q1 * q2; total = 1 << nb; surv = 0
    chunk = 1 << min(nb, 20)
    for base in range(0, total, chunk):
        r = np.arange(base, base + chunk, dtype=np.uint64)
        bit = lambda k: ((r >> np.uint64(k)) & np.uint64(1)).astype(np.int8)
        phi = [bit(b) for b in range(q2)]; psi = [bit(q2 + a) for a in range(q1)]
        M = [[bit(q2 + q1 + a * q2 + b) for b in range(q2)] for a in range(q1)]
        k = np.zeros(chunk, dtype=bool)
        k |= np.all(np.array(phi) == phi[0], axis=0); k |= np.all(np.array(psi) == psi[0], axis=0)
        has_phi = [np.any(np.array(phi) == c, axis=0) for c in (0, 1)]
        has_psi = [np.any(np.array(psi) == c, axis=0) for c in (0, 1)]
        for a in range(q1):
            for b in range(q2):
                k |= (phi[b] == psi[a]) & (psi[a] == M[a][b])
        for a in range(q1):
            row = np.array(M[a]); const = np.all(row == row[0], axis=0)
            for c in (0, 1): k |= const & (row[0] == c) & has_phi[c]
        for b in range(q2):
            colm = np.array([M[a][b] for a in range(q1)]); const = np.all(colm == colm[0], axis=0)
            for c in (0, 1): k |= const & (colm[0] == c) & has_psi[c]
        surv += int((~k).sum())
    return surv
for q in [(2, 2), (2, 3), (3, 3), (2, 4), (3, 4), (4, 4)]:
    out.append(f"LPq q={q}: survivors={lpq_survivors(*q)}")

# ---------------- Abel C: GS witnesses
def gs_check(p, e, g, signs):
    ind = {}; x = 1
    for k in range(p - 1): ind[x] = k; x = x * g % p
    assert len(ind) == p - 1
    seqs = [[s[0]] + [s[1 + ind[t] % e] for t in range(1, p)] for s in signs]
    paf = [sum(sum(a[i] * a[(i + sh) % p] for i in range(p)) for a in seqs) for sh in range(1, p)]
    C = lambda a: np.array([[a[(j - i) % p] for j in range(p)] for i in range(p)], dtype=np.int64)
    Rm = np.fliplr(np.eye(p, dtype=np.int64))
    A, Bc, Cc, Dc = [C(a) for a in seqs]
    Hm = np.block([[A, Bc @ Rm, Cc @ Rm, Dc @ Rm],
                   [-Bc @ Rm, A, Dc.T @ Rm, -Cc.T @ Rm],
                   [-Cc @ Rm, -Dc.T @ Rm, A, Bc.T @ Rm],
                   [-Dc @ Rm, Cc.T @ Rm, -Bc.T @ Rm, A]])
    ok = np.array_equal(Hm @ Hm.T, 4 * p * np.eye(4 * p, dtype=np.int64)) and set(np.unique(Hm)) <= {-1, 1}
    Hf = Hm.copy(); Hf[0, 0] *= -1
    red = not np.array_equal(Hf @ Hf.T, 4 * p * np.eye(4 * p, dtype=np.int64))
    f = (p - 1) // e
    r = [sum(s[1:]) for s in signs]; Rs = sum(v * v for v in r); cross = sum(s[0] * ri for s, ri in zip(signs, r))
    return all(v == 0 for v in paf), ok, red, (f * Rs + 2 * cross == 4 * e), f <= e + 1, (f == e + 1, Rs, cross)
path = sys.argv[1]
res = []; ext = []
for ln in open(path):
    d = json.loads(ln)
    pafok, ok, red, rs_eq, rs_bd, ex = gs_check(d['p'], d['e'], d['g'], d['witness_signs'])
    res.append((d['p'], d['e'], pafok, ok, red, rs_eq, rs_bd))
    if ex[0]: ext.append((d['p'], d['e'], ex[1], ex[2]))
out.append(f"Abel C witnesses: n={len(res)} PAF0={sum(r[2] for r in res)} HHt=4pI={sum(r[3] for r in res)} redflip_fails={sum(r[4] for r in res)} RS_identity={sum(r[5] for r in res)} f<=e+1={sum(r[6] for r in res)}")
out.append(f"  primes covered: {sorted(set(r[0] for r in res if r[3]))}; extremal f=e+1 (p,e,R,sum s0 r): {ext}")
print("\n".join(out))
