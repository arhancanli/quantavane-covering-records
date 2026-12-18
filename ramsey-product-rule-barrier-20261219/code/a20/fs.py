# A-20 Theorem FS test: fixed-seed (left-fold) PHI iteration G_{j+1} = G_j (x) H0 (A-19's main data family).
# If f1 forgets the fine bit on coarse class 1-c (f1(1-c,0) = f1(1-c,1) = v) and H0 has a 4-state clique Y of state (c, c^v),
# |Y| = q, then W_{j+3} = {(x, h0, y, y) : x in W_j, y in Y} is a coarse (1-c)-clique of G_{j+3}: omega_{1-c} multiplies by q
# every 3 levels while log N grows linearly -> base -> 1.  Program 1: OP-table left fold (vectorised). Program 2: a19lib.product
# whole-matrix agreement at N 512 (linear sigma) + recursive if-logic fold on witness pairs.
import sys, os, time, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'a19'))
import numpy as np, a19lib as L
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'phi_common.py')).read())
labels = [(0, 0), (0, 1), (1, 0), (1, 1)]; cls8 = {1: 0, 7: 0, 2: 1, 6: 1, 3: 2, 5: 2, 4: 3}
def seed_states(p):
    S = np.full((8, 8), 4, np.int8)
    for u in range(8):
        for w in range(8):
            if u != w: a, s = labels[p[cls8[(w - u) % 8]]]; S[u, w] = 2 * a + s
    return S
SA, SB = seed_states((0, 1, 2, 3)), seed_states((0, 2, 3, 1))     # A-19 factory19 seeds A0, B0
def fold1(A, B, T):
    s = SA[A[:, 0], B[:, 0]]
    for i in range(1, A.shape[1]): s = T[s, SB[A[:, i], B[:, i]]]
    return s
def st2(S, u, w):
    if u == w: return None
    k = int(S[u, w]); return (k >> 1, k & 1)
def fold2(a, b, f1, f2, m):
    s = st2(SA, a[0], b[0])
    for i in range(1, len(a)): s = op2(s, st2(SB, a[i], b[i]), f1, f2, m)
    return s
def seedpair(S):
    return (np.where(S == 4, -1, S >> 1).astype(np.int8), np.where(S == 4, -1, S & 1).astype(np.int8))
t0 = time.time(); rng = np.random.default_rng(1219)
# agreement with a19lib at N 512 (G_2 = (A0 x B0) x B0), linear sigma
ag = 0; tests = [0, 640, 5, 1500, 77, 2047]
for li in tests:
    sig = lin2sig(li); T = OPtab(sig); sg = L.sig_from_int(li); G = L.product(L.product(seedpair(SA), seedpair(SB), sg), seedpair(SB), sg)
    tup = np.array(np.unravel_index(np.arange(512), (8, 8, 8))).T; I, J = np.meshgrid(range(512), range(512), indexing='ij'); I, J = I.ravel(), J.ravel()
    st = np.full(512 * 512, 4, np.int8); mk = I != J; st[mk] = fold1(tup[I[mk]], tup[J[mk]], T)
    ref = np.where(G[0] < 0, 4, 2 * G[0] + G[1]).astype(np.int8).ravel(); ag += int((st == ref).all())
log('AGREE fold evaluator vs a19lib.product, whole G_2 (N 512): %d/%d' % (ag, len(tests)))
def max4(S, state):
    best = []
    for r in range(8, 0, -1):
        for Y in itertools.combinations(range(8), r):
            if all(S[u, w] == state for u, w in itertools.combinations(Y, 2)): return list(Y)
    return best
cands = [('lin0', lin2sig(0)), ('lin640', lin2sig(640)), ('lin1500', lin2sig(1500))]
while len(cands) < 9:
    s = int(rng.integers(0, 1 << 24)); f1, f2, m = tables(s)
    if f1[0] == f1[1] or f1[2] == f1[3]: cands.append(('rand', s))
reds = []
while len(reds) < 3:
    s = int(rng.integers(0, 1 << 24)); f1, f2, m = tables(s)
    if f1[0] != f1[1] and f1[2] != f1[3]: reds.append(('redNF', s))
summary = []
for name, sig in cands + reds:
    T = OPtab(sig); f1, f2, m = tables(sig)
    # G_2 (N 512) exact coarse cliques
    tup = np.array(np.unravel_index(np.arange(512), (8, 8, 8))).T; I, J = np.meshgrid(range(512), range(512), indexing='ij')
    st = np.full((512, 512), 4, np.int8); mk = (I != J); st[mk] = fold1(tup[I[mk]], tup[J[mk]], T)
    best = None
    for c in (0, 1):
        e = 1 - c; forget = f1[2 * e] == f1[2 * e + 1]; v = f1[2 * e]
        Y = max4(SB, 2 * c + (c ^ v)) if (forget or name.startswith('red')) else []
        if len(Y) >= 2 and (best is None or len(Y) > len(best[1])): best = (c, Y, forget)
    if best is None: log(name, sig, 'no usable (c, Y)'); continue
    c, Y, forget = best
    w, Wi, nd, ex = L.omega_vt((st >> 1) == (1 - c)); W = tup[Wi]
    line = '%s sigma %d f1-forgets(class %d) %s q %d | G_2 omega_%d = %d exact %s' % (name, sig, 1 - c, forget, len(Y), 1 - c, w, ex)
    oks = []
    for lev in (5, 8, 11):
        W = np.array([np.concatenate([x, [0], [y], [y]]) for x in W for y in Y]); P = len(W); I2, J2 = np.triu_indices(P, 1)
        ok1 = bool(((fold1(W[I2], W[J2], T) >> 1) == (1 - c)).all())
        smp = rng.choice(len(I2), min(3000, len(I2)), replace=False)
        ok2 = all(fold2(tuple(W[I2[k]]), tuple(W[J2[k]]), f1, f2, m)[0] == 1 - c for k in smp)
        oks.append(ok1 and ok2)
        line += ' | G_%d (N 8^%d): witness %d prog1 %s prog2 %s base <= %.4f' % (lev, lev + 1, P, ok1, ok2, 8 ** ((lev + 1) / (P + 1)))
    log(line); summary.append((name, all(oks)))
log('SUMMARY FS witnesses mono at G_5, G_8, G_11 (both programs): %d/%d forgetting sigma; RED (f1 fine-preserving on both classes) mono: %d/%d' % (
    sum(ok for n, ok in summary if not n.startswith('red')), sum(1 for n, ok in summary if not n.startswith('red')),
    sum(ok for n, ok in summary if n.startswith('red')), sum(1 for n, ok in summary if n.startswith('red'))))
log('RESULT fs secs %.0f' % (time.time() - t0))
