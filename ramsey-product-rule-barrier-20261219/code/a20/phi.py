# A-20 INFINITE-shelf tests for PHI (any local fine rule sigma): Lemma GR (grid), Theorem SQ (squaring: omega(G_{j+2}) >=
# M_0(G_j) M_1(G_j), M_c = largest 4-state clique of a state with coarse colour c), Corollary D (diagonal-constant sigma:
# omega(G_{j+3}) >= omega_0(G_j) omega_1(G_j)), associativity census of all 2^24 sigma.
# States: k = 2*alpha + s (0..3), E = 4. sigma = 24-bit int: f1[x] = bit x, f2[y] = bit 4+y, m[x][y] = bit 8+4x+y.
# Program 1: OP-table tree evaluator (vectorised). Program 2: a19lib.product (linear sigma) for whole G_1, G_2 matrices,
# and a recursive if-logic evaluator straight from the definition for witness pairs.
import sys, os, time, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'a19'))
import numpy as np, a19lib as L
def log(*a): print(time.strftime('%H:%M:%S'), *a, flush=True)
rng = np.random.default_rng(20261219)
def tables(sig):
    f1 = [(sig >> x) & 1 for x in range(4)]; f2 = [(sig >> (4 + y)) & 1 for y in range(4)]
    m = [[(sig >> (8 + 4 * x + y)) & 1 for y in range(4)] for x in range(4)]; return f1, f2, m
def OPtab(sig):
    f1, f2, m = tables(sig); T = np.full((5, 5), 4, np.int8)
    for x in range(5):
        for y in range(5):
            if x == 4 and y == 4: continue
            if x == 4: T[x, y] = 2 * (y >> 1) + f2[y]
            elif y == 4: T[x, y] = 2 * (x >> 1) + f1[x]
            else:
                a, b = x >> 1, y >> 1; T[x, y] = 2 * ((1 - a) if a == b else ((x & 1) ^ (y & 1))) + m[x][y]
    return T
def lin2sig(i):
    """a19lib linear sigma int -> 24-bit table sigma"""
    l1, l2, mm = L.sig_from_int(i); s = 0
    for x in range(4):
        a, b = x >> 1, x & 1
        s |= ((l1[0] * a ^ l1[1] * b ^ l1[2]) & 1) << x; s |= ((l2[0] * a ^ l2[1] * b ^ l2[2]) & 1) << (4 + x)
        for y in range(4):
            c, d = y >> 1, y & 1; s |= ((mm[0] * a ^ mm[1] * b ^ mm[2] * c ^ mm[3] * d ^ mm[4]) & 1) << (8 + 4 * x + y)
    return s
# seed: Z8, classes {+-1},{+-2},{+-3},{4} -> states 0,1,2,3 (coarse 0 on +-1,+-2; coarse 1 on +-3,4)
S0 = np.full((8, 8), 4, np.int8)
for u in range(8):
    for v in range(8):
        if u != v: S0[u, v] = {1: 0, 7: 0, 2: 1, 6: 1, 3: 2, 5: 2, 4: 3}[(v - u) % 8]
def eval1(A, B, T):
    """program 1: A, B (P x 2^j) Z8 tuples -> states (P,) by the balanced tree of OP"""
    s = S0[A, B]
    while s.shape[1] > 1: s = T[s[:, 0::2], s[:, 1::2]]
    return s[:, 0]
def op2(x, y, f1, f2, m):
    if x is None and y is None: return None
    if x is None: return (y[0], f2[2 * y[0] + y[1]])
    if y is None: return (x[0], f1[2 * x[0] + x[1]])
    if x[0] == y[0]: c = 1 - x[0]
    else: c = x[1] ^ y[1]
    return (c, m[2 * x[0] + x[1]][2 * y[0] + y[1]])
def eval2(a, b, f1, f2, m):
    """program 2: recursive, from the definition; returns (alpha, s) or None"""
    if len(a) == 1:
        if a[0] == b[0]: return None
        k = {1: 0, 7: 0, 2: 1, 6: 1, 3: 2, 5: 2, 4: 3}[(b[0] - a[0]) % 8]; return (k >> 1, k & 1)
    h = len(a) // 2
    return op2(eval2(a[:h], b[:h], f1, f2, m), eval2(a[h:], b[h:], f1, f2, m), f1, f2, m)
def level_matrix(j, T):
    n = 8 ** j; idx = np.arange(n); tup = np.array([(idx // 8 ** (j - 1 - i)) % 8 for i in range(j)]).T
    out = np.empty((n, n), np.int8)
    for r in range(0, n, 512): A = np.repeat(tup[r:r + 512], n, 0); B = np.tile(tup, (min(512, n - r), 1)); out[r:r + 512] = eval1(A, B, T).reshape(-1, n)
    return out, tup
def vt_clique(Mbool, nodelimit):
    w, W, nd, ex = L.omega_vt(Mbool, nodelimit=nodelimit); return w, W, ex
def check_mono(Wt, T, sig, coarse_c, full2):
    Wt = np.asarray(Wt); P = len(Wt); I, J = np.triu_indices(P, 1); st = eval1(Wt[I], Wt[J], T)
    ok1 = bool(((st >> 1) == coarse_c).all())
    f1, f2, m = tables(sig); q = range(len(I)) if full2 else rng.choice(len(I), min(4000, len(I)), replace=False)
    ok2 = all(eval2(tuple(Wt[I[k]]), tuple(Wt[J[k]]), f1, f2, m)[0] == coarse_c for k in q)
    return ok1, ok2
t0 = time.time()
# ---------- 1. program agreement: whole G_1, G_2 state matrices vs a19lib.product (linear sigma)
seedA = (np.where(S0 == 4, -1, S0 >> 1).astype(np.int8), np.where(S0 == 4, -1, S0 & 1).astype(np.int8))
agree = 0; lins = [0, 640, 1023, 1500, 77, 2047]
for li in lins:
    sig = lin2sig(li); T = OPtab(sig); sg = L.sig_from_int(li)
    G1 = L.product(seedA, seedA, sg); G2 = L.product(G1, G1, sg)
    M2, _ = level_matrix(4, T); ref = np.where(G2[0] < 0, 4, 2 * G2[0] + G2[1]).astype(np.int8); agree += int((M2 == ref).all())
log('AGREE program1 OP-tree vs a19lib.product on whole G_2 (N 4096) state matrices: %d/%d linear sigma' % (agree, len(lins)))
# ---------- 2. Theorem SQ and Corollary D witnesses
def deltas(sig):
    f1, f2, m = tables(sig); return [(m[2 * e][2 * e], m[2 * e + 1][2 * e + 1]) for e in (0, 1)]   # (m((e,0),(e,0)), m((e,1),(e,1)))
def build_SQ(X, a, Y, b, j):
    """X: 4-state clique of state a (coarse 1-c), Y: state b (coarse c), tuples of length 2^j in G_j. Returns witness in G_{j+2}, colour."""
    c = b >> 1; d = (a & 1) ^ (b & 1)
    if d == 1 - c: W = [np.concatenate([x, y, x, Y[0]]) for x in X for y in Y]; col = c
    else: W = [np.concatenate([x, y, X[0], y]) for x in X for y in Y]; col = 1 - c
    return np.array(W), col
res = []
sigs = [('lin0-const', lin2sig(0)), ('lin640-xor', lin2sig(640))]
while len(sigs) < 7:
    s = int(rng.integers(0, 1 << 24)); dl = deltas(s)
    if dl[0][0] == dl[0][1] and dl[1][0] == dl[1][1]: sigs.append(('randD', s))
while len(sigs) < 11:
    s = int(rng.integers(0, 1 << 24)); dl = deltas(s)
    if not (dl[0][0] == dl[0][1] and dl[1][0] == dl[1][1]): sigs.append(('randND', s))
for name, sig in sigs:
    T = OPtab(sig); M2, tup2 = level_matrix(4, T); dl = deltas(sig); dconst = dl[0][0] == dl[0][1] and dl[1][0] == dl[1][1]
    # 4-state cliques per state at G_2 (exact), coarse cliques (witness, node limited)
    M4 = {}
    for a in range(4): w, W, ex = vt_clique(M2 == a, 400000); M4[a] = (w, tup2[W], ex)
    K = {}
    for c in (0, 1): w, W, ex = vt_clique((M2 >> 1) == c, 300000); K[c] = (w, tup2[W], ex)
    # SQ: best (a, b) with opposite coarse colours
    best = max(((M4[a][0] * M4[b][0], a, b) for a in range(4) for b in range(4) if (a >> 1) != (b >> 1)))
    _, a, b = best; Wsq, colsq = build_SQ(M4[a][1], a, M4[b][1], b, 2)
    ok = check_mono(Wsq, T, sig, colsq, full2=len(Wsq) <= 120)
    line = '%s sigma %d dconst %s | G_2: M4 %s coarse omega >= (%d,%d) | SQ witness in G_4 (N 2^48): size %d colour %d prog1 %s prog2 %s base <= %.4f' % (
        name, sig, dconst, [M4[q][0] for q in range(4)], K[0][0], K[1][0], len(Wsq), colsq, ok[0], ok[1], 2 ** (48 / (len(Wsq) + 1)))
    # Cor D: diagonal of coarse cliques of G_2 inside G_3, then SQ at level 3 -> witness in G_5 (N 2^96)
    Dg = {c: np.array([np.concatenate([x, x]) for x in K[1 - c][1]]) for c in (0, 1)}   # D_c: coarse c, fine delta_c
    ae = 2 * 1 + dl[0][0]; be = 2 * 0 + dl[1][0]    # D_1 = diag of a coarse-0 clique: state (1, m((0,s),(0,s))) plays X; D_0 plays Y
    Wd, cold = build_SQ(Dg[1], ae, Dg[0], be, 3)
    okd = check_mono(Wd, T, sig, cold, full2=False)
    line += ' | CorD witness in G_5 (N 2^96): size %d colour %d prog1 %s prog2(sample) %s base <= %.4f' % (len(Wd), cold, okd[0], okd[1], 2 ** (96 / (len(Wd) + 1)))
    log(line); res.append((name, dconst, ok, okd, len(Wsq), len(Wd)))
nD = [r for r in res if r[1]]; nN = [r for r in res if not r[1]]
log('SUMMARY SQ witnesses mono (both programs): %d/%d; CorD witnesses mono for diagonal-constant sigma: %d/%d; RED CorD on non-constant sigma mono: %d/%d (expected 0)' % (
    sum(r[2][0] and r[2][1] for r in res), len(res), sum(r[3][0] and r[3][1] for r in nD), len(nD), sum(r[3][0] for r in nN), len(nN)))
# ---------- 3. associativity census over all 2^24 sigma (balanced-tree regrouping of the fixed-seed iteration)
coarse = np.zeros((5, 5), np.int64); shift = np.zeros((5, 5), np.int64)
for x in range(5):
    for y in range(5):
        if x == 4 and y == 4: continue
        if x == 4: coarse[x, y] = y >> 1; shift[x, y] = 4 + y
        elif y == 4: coarse[x, y] = x >> 1; shift[x, y] = x
        else:
            a, b = x >> 1, y >> 1; coarse[x, y] = (1 - a) if a == b else ((x & 1) ^ (y & 1)); shift[x, y] = 8 + 4 * x + y
def opv(I, X, Y):
    both = (X == 4) & (Y == 4); r = 2 * coarse[X, Y] + ((I >> shift[X, Y]) & 1); return np.where(both, 4, r)
nassoc = 0; ncoarse = 0; examples = []
def census(I):
    okf = np.ones(len(I), bool); okc = np.ones(len(I), bool)
    for x, y, z in itertools.product(range(5), repeat=3):
        if x == y == z == 4: continue
        X = np.full(len(I), x); Y = np.full(len(I), y); Z = np.full(len(I), z)
        l = opv(I, opv(I, X, Y), Z); r = opv(I, X, opv(I, Y, Z)); okf &= l == r; okc &= (l >> 1) == (r >> 1)
    return okf, okc
# hand lemma AS: associative => f1 = f2 = fine identity (low byte 170); so census (i) all 2^16 m with low byte 170, (ii) 2^18 random others
I = (np.arange(1 << 16, dtype=np.int64) << 8) | 170; okf, okc = census(I); nassoc = int(okf.sum()); ncoarse = int(okc.sum()); examples = [int(v) for v in I[okf][:5]]
J = rng.integers(0, 1 << 24, 1 << 18).astype(np.int64); J = J[(J & 255) != 170]; okfJ, okcJ = census(J)
log('ASSOC (ii) random sigma with f1,f2 != identity: %d sampled, associative %d (lemma AS predicts 0), coarse-associative %d' % (len(J), int(okfJ.sum()), int(okcJ.sum())))
log('ASSOC (i) f1 = f2 = identity, all 2^16 m: fully associative %d, coarse-associative %d, examples %s' % (nassoc, ncoarse, examples))
log('RESULT phi secs %.0f' % (time.time() - t0))
