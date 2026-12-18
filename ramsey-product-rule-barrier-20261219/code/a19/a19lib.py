# A-19 library: 4-state seeds, the rule PHI, products with a fine-output rule sigma, exact clique numbers via libmc.
import numpy as np, ctypes, os, random
_L = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libmc.dylib'))
_L.mc.restype = ctypes.c_int
_L.mc.argtypes = [ctypes.c_int, ctypes.c_void_p, ctypes.c_int, ctypes.c_longlong, ctypes.c_void_p, ctypes.c_void_p]
def bits(M):
    """bool adjacency matrix (n x n, zero diag) -> uint64 bitset rows"""
    n = M.shape[0]; W = (n + 63)//64
    P = np.zeros((n, W*64), dtype=bool); P[:, :n] = M
    return np.packbits(P.reshape(n, W, 64)[:, :, ::-1], axis=2).view('>u8').astype(np.uint64).reshape(n, W) if False else _pack(P, n, W)
def _pack(P, n, W):
    out = np.zeros((n, W), dtype=np.uint64)
    for w in range(W):
        blk = P[:, 64*w:64*w+64].astype(np.uint64)
        out[:, w] = (blk << np.arange(64, dtype=np.uint64)).sum(axis=1, dtype=np.uint64)
    return np.ascontiguousarray(out)
def omega(M, lb=0, nodelimit=0):
    """exact clique number of graph M (bool matrix). returns (omega, witness, nodes, exact)"""
    n = M.shape[0]
    if n == 0: return 0, [], 0, True
    # degree order (high degree first gives good colourings)
    order = np.argsort(-M.sum(1), kind='stable'); Mo = M[np.ix_(order, order)]
    B = bits(Mo); wit = np.zeros(n + 2, dtype=np.int32); nodes = ctypes.c_longlong(0)
    r = _L.mc(n, B.ctypes.data, lb, nodelimit, wit.ctypes.data, ctypes.byref(nodes))
    exact = r >= 0; w = r if exact else -1 - r
    W = [int(order[i]) for i in wit[:w]] if w > lb else []
    if W:  # independent witness check
        assert all(M[a, b] for a in W for b in W if a != b), 'witness not a clique'
    return w, W, nodes.value, exact
def omega_vt(M, **kw):
    """vertex-transitive graph: omega = 1 + omega(N(0))"""
    nb = np.nonzero(M[0])[0]; w, W, nd, ex = omega(M[np.ix_(nb, nb)], **kw)
    return w + 1, [0] + [int(nb[i]) for i in W], nd, ex
# ---- seeds: col[x,y] in {0 (R), 1 (B)}, fine[x,y] in {0,1}; diagonal = -1 (E)
def circulant_seed(n, cls_col, cls_fine):
    """cls_col / cls_fine: dict difference d (1..n-1) -> bit; must be symmetric"""
    C = -np.ones((n, n), dtype=np.int8); F = -np.ones((n, n), dtype=np.int8)
    for x in range(n):
        for y in range(n):
            if x != y: d = (y - x) % n; C[x, y] = cls_col[d]; F[x, y] = cls_fine[d]
    return C, F
def quartic17(pairing=((0, 2), (1, 3)), fine=((0, 1), (0, 1))):
    """Z_17 quartic classes C0..C3 (index mod 4 of discrete log base 3); coarse R = pairing[0];
    fine bit of class pairing[k][i] = fine[k][i]"""
    p = 17; g = 3; ind = {pow(g, i, p): i for i in range(p - 1)}
    col = {}; fb = {}
    for d in range(1, p):
        c = ind[d] % 4
        for k in (0, 1):
            if c in pairing[k]: col[d] = k; fb[d] = fine[k][pairing[k].index(c)]
    return circulant_seed(p, col, fb)
# ---- the rule PHI (Lemma U normal form) and a fine-output rule sigma
def product(G, H, sig):
    """G, H = (col, fine) matrices. sig = (l1, l2, m): fine output on (a,E): l1 . (al, s, 1); on (E,b): l2 . (be, t, 1);
    on (a,b): m . (al, s, be, t, 1) over F2. Returns (col, fine) of G (x)_PHI H on V(G) x V(H) (index x*nH + y)."""
    (Ca, Sa), (Cb, Sb) = G, H; n1, n2 = Ca.shape[0], Cb.shape[0]
    a = Ca[:, None, :, None].astype(np.int16); s = Sa[:, None, :, None].astype(np.int16)
    b = Cb[None, :, None, :].astype(np.int16); t = Sb[None, :, None, :].astype(np.int16)
    a, s, b, t = np.broadcast_arrays(a, s, b, t)
    Ex = a < 0; Ey = b < 0
    col = np.where(Ex, b, np.where(Ey, a, np.where(a == b, 1 - a, s ^ t)))
    l1, l2, m = sig
    f1 = (l1[0]*a ^ l1[1]*s ^ l1[2]) & 1; f2 = (l2[0]*b ^ l2[1]*t ^ l2[2]) & 1
    f12 = (m[0]*a ^ m[1]*s ^ m[2]*b ^ m[3]*t ^ m[4]) & 1
    fine = np.where(Ex, f2, np.where(Ey, f1, f12))
    both = Ex & Ey; col = np.where(both, -1, col); fine = np.where(both, -1, fine)
    N = n1*n2
    return col.reshape(N, N).astype(np.int8), fine.reshape(N, N).astype(np.int8)
def sig_from_int(i):
    l1 = [(i >> k) & 1 for k in range(3)]; l2 = [(i >> k) & 1 for k in range(3, 6)]; m = [(i >> k) & 1 for k in range(6, 11)]
    return (l1, l2, m)
def mono_omegas(C, vt=True, nodelimit=0):
    out = []
    for c in (0, 1):
        M = (C == c)
        out.append((omega_vt if vt else omega)(M, nodelimit=nodelimit))
    return out
def rand_omega(N, seed, nodelimit=0):
    rng = np.random.default_rng(seed); U = np.triu(rng.random((N, N)) < .5, 1); M = U | U.T
    a = omega(M, nodelimit=nodelimit); b = omega(~M & ~np.eye(N, dtype=bool), nodelimit=nodelimit)
    return max(a[0], b[0]), a[3] and b[3]
