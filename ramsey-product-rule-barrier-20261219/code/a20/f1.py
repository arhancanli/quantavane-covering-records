# A-20 FINITE part 1: the 3-ary rule 21322721 on P5 (N 125), program 2 for its exact clique numbers, reds,
# and the diagonal iteration G_{j+1} = F(G_j, G_j, G_j) at j = 2 (N 5^9) and j = 3 (N 5^27) with certified witnesses.
# Program 1 = A-19 libmc (sweep3.c omega3 + a19lib.omega). Program 2 = pure-Python Bron-Kerbosch (Tomita pivot) on the
# full 125-vertex graph, rule bits decoded by a separate routine; witness checks by two separate colour evaluators.
import sys, os, time, itertools, ctypes
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'a19'))
import numpy as np, a19lib as L
R0 = 21322721
lib = L._L; lib.omega3.restype = ctypes.c_int; lib.omega3.argtypes = [ctypes.c_uint32, ctypes.c_int]
def log(*a): print(time.strftime('%H:%M:%S'), *a, flush=True)
# ---- program 2 decoding: rule as dict on type triples, string based
def decode(r):
    s = format(r, '026b')[::-1]          # s[t] = bit t
    out = {}
    for a in '012':
        for b in '012':
            for c in '012':
                if a + b + c == '000': continue
                out[(int(a), int(b), int(c))] = int(s[int(a + b + c, 3) - 1])
    return out
def typ5(d): d %= 5; return 0 if d == 0 else (1 if d in (1, 4) else 2)
V = [(x // 25, (x // 5) % 5, x % 5) for x in range(125)]
def graph2(r, c):
    F = decode(r); adj = [0] * 125
    for i in range(125):
        for j in range(125):
            if i != j and F[tuple(typ5(V[i][k] - V[j][k]) for k in range(3))] == c: adj[i] |= 1 << j
    return adj
def bk(adj):
    best = [0, []]
    def rec(R, P, X):
        if not P and not X:
            if len(R) > best[0]: best[0] = len(R); best[1] = list(R)
            return
        if len(R) + bin(P).count('1') <= best[0]: return
        u = max(((P | X) >> 0).bit_length() - 1, 0)
        # pivot: vertex of P|X with most neighbours in P
        bu, bc = -1, -1; Q = P | X
        while Q:
            v = (Q & -Q).bit_length() - 1; Q &= Q - 1; cnt = bin(P & adj[v]).count('1')
            if cnt > bc: bc, bu = cnt, v
        C = P & ~adj[bu]
        while C:
            v = (C & -C).bit_length() - 1; C &= C - 1
            rec(R + [v], P & adj[v], X & adj[v]); P &= ~(1 << v); X |= 1 << v
    rec([], (1 << len(adj)) - 1, 0)
    return best[0], best[1]
def prog1(r): return lib.omega3(r, 1), lib.omega3(r, 0)
def prog2(r): return tuple(bk(graph2(r, c))[0] for c in (1, 0))
t0 = time.time()
p1, p2 = prog1(R0), prog2(R0)
log('RULE', R0, 'program1 (R,B)', p1, 'program2 (R,B)', p2, 'agree', p1 == p2)
# reds: every single-bit flip, both programs
agree = 0; flips = []
for t in range(26):
    r = R0 ^ (1 << t); a, b = prog1(r), prog2(r); agree += (a == b); flips.append(max(b))
log('RED one-bit flips: programs agree %d/26; max-omega of flips %s; min %d (> 6 means every flip is worse)' % (agree, sorted(flips), min(flips)))
# ---- TLEX description check (A-19 invent_tlex mode 0) vs the bits, up to the 96-element group
beats = [[(l - i) % 3 in range(1, 2) for l in range(3)] for i in range(3)]
def tlex_bits():
    out = {}
    for k in range(1, 27):
        rho = [(k // 3 ** (2 - i)) % 3 for i in range(3)]; J = [i for i in range(3) if rho[i]]
        src = [i for i in J if all(beats[i][l] for l in J if l != i)]; col = [rho[i] - 1 for i in J]
        if src: c = col[J.index(src[0])]
        else:
            x = 0
            for v in col: x ^= v
            c = x ^ (1 if len(J) % 2 == 1 else 0)
        out[tuple(rho)] = 1 - c
    return out
TL = tlex_bits(); D0 = decode(R0)
def act(F, perm, sw, fl):
    G = {}
    for k, v in F.items():
        s = [k[perm[i]] for i in range(3)]; s = tuple((3 - q) if (q and (sw >> i) & 1) else q for i, q in enumerate(s)); G[s] = v ^ fl
    return G
hits = [(p, sw, fl) for p in itertools.permutations(range(3)) for sw in range(8) for fl in range(2) if act(D0, p, sw, fl) == TL]
log('TLEX description equals rule %d up to group: %d group elements map it (first %s)' % (R0, len(hits), hits[:1]))
# ---- iteration. level-1 colouring C1[x, y] (x, y in Z5^3), colour bit 1/0.  tau maps a colour bit to an input type.
Fbits = np.zeros(27, np.int8)
for k, v in D0.items(): Fbits[k[0] * 9 + k[1] * 3 + k[2]] = v
def eval_np(A, B, tau):
    """program 1 evaluator: A, B (P x 3^j) digit arrays in Z5 -> colour bits of the level-j pairs (A != B rows)"""
    d = (A.astype(np.int8) - B.astype(np.int8)) % 5
    t = np.where(d == 0, 0, np.where((d == 1) | (d == 4), 1, 2)).astype(np.int16)
    while t.shape[1] > 1:
        idx = t[:, 0::3] * 9 + t[:, 1::3] * 3 + t[:, 2::3]
        col = Fbits[idx]; t = np.where(idx == 0, 0, np.where(col == 1, tau[1], tau[0]))
        if t.shape[1] == 1: break
    return Fbits[idx[:, 0]] if False else col[:, 0]
def eval_rec(a, b, tau):
    """program 2 evaluator: recursive on tuples, dict rule; returns colour bit, or None if a == b"""
    n = len(a)
    if n == 1:
        return None
    if n == 3:
        k = tuple(typ5(a[i] - b[i]) for i in range(3))
    else:
        m = n // 3; k = []
        for i in range(3):
            c = eval_rec(a[i * m:(i + 1) * m], b[i * m:(i + 1) * m], tau)
            k.append(0 if c is None else tau[c])
        k = tuple(k)
    return None if k == (0, 0, 0) else D0[k]
def check_clique(W, c, tau, sample2=None):
    W = np.asarray(W); P = len(W); I, J = np.triu_indices(P, 1)
    ok1 = True
    for s in range(0, len(I), 200000):
        col = eval_np(W[I[s:s + 200000]], W[J[s:s + 200000]], tau); ok1 &= bool((col == c).all())
    idx = range(len(I)) if sample2 is None else np.random.default_rng(1).choice(len(I), min(sample2, len(I)), replace=False)
    ok2 = all(eval_rec(tuple(W[I[q]]), tuple(W[J[q]]), tau) == c for q in idx)
    return ok1, ok2
# level-1 witnesses (program 1, exact, both colours)
M1 = np.array(V)
def C1mat():
    I, J = np.meshgrid(range(125), range(125), indexing='ij'); I, J = I.ravel(), J.ravel(); m = I != J
    out = -np.ones(125 * 125, np.int8); out[m] = eval_np(M1[I[m]], M1[J[m]], (2, 1)); return out.reshape(125, 125)
C1 = C1mat()
W1 = {}
for c in (0, 1):
    w, wit, _, ex = L.omega(C1 == c); W1[c] = M1[wit]; log('level 1 colour', c, 'omega', w, 'exact', ex)
def templates(tau):
    """3-coordinate templates for output colour c: (J, colours) with F constant = c on every support K inside J"""
    out = {0: [], 1: []}
    for J in [s for k in (1, 2, 3) for s in itertools.combinations(range(3), k)]:
        for cs in itertools.product((0, 1), repeat=len(J)):
            vals = set()
            for k in range(1, len(J) + 1):
                for K in itertools.combinations(range(len(J)), k):
                    key = [0, 0, 0]
                    for q in K: key[J[q]] = tau[cs[q]]
                    vals.add(D0[tuple(key)])
            if len(vals) == 1: out[vals.pop()].append((J, cs))
    return out
for tauname, tau in (('id', (2, 1)), ('swap', (1, 2))):   # tau[bit] = input type; id: colour 1 -> type 1 (P5's +-1 class)
    T = templates(tau); log('tau', tauname, 'templates colour0', T[0], 'colour1', T[1])
    W = {1: W1}
    for lev in (2, 3):
        Wn = {}
        for c in (0, 1):
            best = None
            for J, cs in T[c]:
                size = int(np.prod([len(W[lev - 1][cc]) for cc in cs]))
                if best is None or size > best[0]: best = (size, J, cs)
            size, J, cs = best; L3 = 3 ** (lev - 1)
            parts = []
            for i in range(3):
                if i in J: parts.append(W[lev - 1][cs[J.index(i)]])
                else: parts.append(np.zeros((1, L3), np.int64))
            Wc = np.array([np.concatenate(z) for z in itertools.product(*parts)])
            ok1, ok2 = check_clique(Wc, c, tau, sample2=None if lev == 2 else 20000)
            Wn[c] = Wc; logN = (3 ** lev) * np.log2(5)
            log('tau %s level %d N 5^%d colour %d template J=%s colours=%s witness %d prog1 %s prog2 %s base <= %.4f (sqrt2 1.4142)'
                % (tauname, lev, 3 ** lev, c, J, cs, len(Wc), ok1, 'all' if lev == 2 else 'sample20000', 2 ** (logN / (len(Wc) + 1))) + (' ' + str(ok2)))
        W[lev] = Wn
        # red: break one vertex of the witness (shift one digit) -> must fail
        Wr = W[lev][1].copy(); Wr[0, 0] = (Wr[0, 0] + 1) % 5; Wr[0, -1] = (Wr[0, -1] + 2) % 5
        log('RED tau %s level %d perturbed witness still mono? prog1 %s' % (tauname, lev, check_clique(Wr, 1, tau, sample2=2000)[0]))
    # level-2 greedy extension over all 5^9 vertices (common neighbourhood of the best witness)
    lev2 = W[2]; c = 0 if len(lev2[0]) >= len(lev2[1]) else 1; Wc = lev2[c]; N2 = 5 ** 9
    allv = np.array(np.unravel_index(np.arange(N2), (5,) * 9)).T.astype(np.int8); keep = np.ones(N2, bool)
    for s0 in range(0, N2, 250000):
        blk = allv[s0:s0 + 250000]
        for w in Wc:
            col = eval_np(blk, np.broadcast_to(w.astype(np.int8), blk.shape), tau); same = (blk == w).all(1)
            keep[s0:s0 + 250000] &= (col == c) & ~same
    okx = None; cn = np.nonzero(keep)[0]; ext = 0; ncn = len(cn)
    if len(cn) > 5000: cn = np.sort(np.random.default_rng(3).choice(cn, 5000, replace=False))
    if len(cn):
        sub = allv[cn]; I, J = np.triu_indices(len(cn), 1); col = eval_np(sub[I], sub[J], tau)
        M = np.zeros((len(cn), len(cn)), bool); M[I, J] = col == c; M |= M.T; ext = L.omega(M, nodelimit=3000000)[0]; Wext = np.vstack([Wc, sub[L.omega(M, nodelimit=3000000)[1]]]); okx = check_clique(Wext, c, tau)
    log('tau %s level 2 colour %d: common neighbourhood of the %d-witness has %d vertices (searched %d), extension +%d (extended witness both programs %s) -> omega >= %d, base <= %.4f'
        % (tauname, c, len(Wc), ncn, len(cn), ext, okx if ext else '-', len(Wc) + ext, 2 ** (9 * np.log2(5) / (len(Wc) + ext + 1))))
log('RESULT f1 rule', R0, 'p1', p1, 'p2', p2, 'secs %.0f' % (time.time() - t0))
