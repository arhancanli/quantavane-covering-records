"""Referee's independent checks for claim KK-Q4-13 (SL2 quadric Kakeya), 19 Dec 2026.
Written from scratch by the referee; does not import the lane's code.
Part F: SL2(F_q) lines enumerated as point sets (g + tN inside SL2), Prop 1 over F_q,
        per-direction line counts, exhaustive minimum Kakeya set for q = 2, 3,
        Dvir-on-quadric bound sum_{k<=q} k^2, optional MILP for q = 5, 7 (time-limited).
Part L: Lemma I incidence counts I(P,alpha,delta)*delta^3 for referee-chosen families,
        exact integer arithmetic (alpha = k/N, k integer in [N, 2N]).
Usage: python -I ref_check.py [milp_seconds]
"""
import sys, itertools, math, time
import numpy as np

def log(*a):
    print(*a, flush=True)

# ---------------- Part F ----------------
def fq_lines(q):
    F = range(q)
    pts = [(a, b, c, d) for a in F for b in F for c in F for d in F if (a * d - b * c) % q == 1]
    idx = {p: i for i, p in enumerate(pts)}
    # projective rank-one directions N (det N = 0, N != 0), normalised: first nonzero entry = 1
    dirs = []
    for N in itertools.product(F, repeat=4):
        if N == (0, 0, 0, 0) or (N[0] * N[3] - N[1] * N[2]) % q:
            continue
        nz = next(x for x in N if x)
        if nz == 1:
            dirs.append(N)
    lines = {}  # frozenset -> direction
    for g in pts:
        for N in dirs:
            L = []
            ok = True
            for t in F:
                p = tuple((g[i] + t * N[i]) % q for i in range(4))
                if p not in idx:
                    ok = False
                    break
                L.append(idx[p])
            if ok:
                lines[frozenset(L)] = N
    return pts, dirs, lines

def uw_of(N, q):
    # N = [[a,b],[c,d]] = u w^T ; return u, w
    a, b, c, d = N
    if a or b:
        w = (a, b); u = (1, 0) if a or b else None
        # row 1 = u1 * w, row 2 = u2 * w
        u = (1, 0)
        # find u2 with (c,d) = u2*(a,b)
        for u2 in range(q):
            if (u2 * a - c) % q == 0 and (u2 * b - d) % q == 0:
                return (1, u2), (a, b)
    return (0, 1), (c, d)

def part_F(milp_seconds):
    for q in (2, 3, 5, 7):
        pts, dirs, lines = fq_lines(q)
        bydir = {}
        for L, N in lines.items():
            bydir.setdefault(N, []).append(L)
        per = sorted(set(len(v) for v in bydir.values()))
        # Prop 1: alpha with g w_perp = alpha u
        inv = {x: pow(x, q - 2, q) for x in range(1, q)}
        info = []
        for L, N in lines.items():
            u, w = uw_of(N, q)
            g = pts[next(iter(L))]
            wp = (-w[1] % q, w[0])
            v = ((g[0] * wp[0] + g[1] * wp[1]) % q, (g[2] * wp[0] + g[3] * wp[1]) % q)
            # v = alpha u
            alpha = v[0] * inv[u[0]] % q if u[0] else v[1] * inv[u[1]] % q
            assert (alpha * u[0] - v[0]) % q == 0 and (alpha * u[1] - v[1]) % q == 0 and alpha != 0
            info.append((L, u, w, alpha))
        fails = 0; pairs = 0; meet = 0
        for (L1, u1, w1, a1), (L2, u2, w2, a2) in itertools.combinations(info, 2):
            bu = (u1[0] * u2[1] - u1[1] * u2[0]) % q
            bw = (w1[0] * w2[1] - w1[1] * w2[0]) % q
            if bu == 0 and bw == 0:
                continue  # same direction (parallel family)
            pairs += 1
            m = len(L1 & L2) > 0
            meet += m
            if m != ((a1 * a2 * bu - bw) % q == 0):
                fails += 1
        dvir = q * (q + 1) * (2 * q + 1) // 6
        log(f"F q={q} points={len(pts)} dirs={len(dirs)} lines={len(lines)} lines_per_dir={per} "
            f"prop1_pairs={pairs} meeting={meet} prop1_fails={fails} dvir_bound={dvir}")
        if q <= 3:
            masks = [[sum(1 << i for i in L) for L in bydir[N]] for N in dirs]
            best = None; cnt = 0
            for choice in itertools.product(*masks):
                m = 0
                for x in choice:
                    m |= x
                c = bin(m).count("1")
                if best is None or c < best:
                    best = c
                cnt += 1
            log(f"RESULT F exhaustive q={q} choices={cnt} min_kakeya={best} dvir_bound={dvir} ok={best >= dvir}")
        elif milp_seconds > 0:
            try:
                from scipy.optimize import milp, LinearConstraint, Bounds
                Ls = list(lines.keys()); nL = len(Ls); nP = len(pts)
                nv = nL + nP
                cvec = np.r_[np.zeros(nL), np.ones(nP)]
                rows = []; lo = []; hi = []
                for N in dirs:
                    r = np.zeros(nv)
                    for L in bydir[N]:
                        r[Ls.index(L)] = 1
                    rows.append(r); lo.append(1); hi.append(1)
                for j, L in enumerate(Ls):
                    for i in L:
                        r = np.zeros(nv); r[nL + i] = 1; r[j] = -1
                        rows.append(r); lo.append(0); hi.append(np.inf)
                A = np.array(rows)
                t0 = time.time()
                res = milp(cvec, constraints=LinearConstraint(A, lo, hi), integrality=np.ones(nv),
                           bounds=Bounds(0, 1), options={"time_limit": milp_seconds, "disp": False})
                lb = getattr(res, "mip_dual_bound", None)
                log(f"RESULT F milp q={q} status={res.status} best={None if res.x is None else round(res.fun)} "
                    f"dual_bound={lb} t={time.time() - t0:.0f}s dvir_bound={dvir}")
            except Exception as e:
                log(f"F milp q={q} error {e!r}")

# ---------------- Part L ----------------
def count_I(N, K):
    """K: (N+1)x(N+1) int array, alpha(i/N, j/N) = K[i,j]/N, K in [N, 2N].
    pairs (p,p') with |k k' (i'-i) - N^2 (j'-j)| <= N^2 (i.e. |F| <= delta = 1/N)."""
    n = N + 1
    I, J = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    I = I.ravel().astype(np.int64); J = J.ravel().astype(np.int64); Kf = K.ravel().astype(np.int64)
    tot = 0; B = 1024; N2 = N * N
    for s in range(0, len(I), B):
        F = Kf[s:s + B, None] * Kf[None, :] * (I[None, :] - I[s:s + B, None]) - N2 * (J[None, :] - J[s:s + B, None])
        tot += int((np.abs(F) <= N2).sum())
    return tot

def families(N, rng):
    n = N + 1
    i = np.arange(n)[:, None] * np.ones((1, n), dtype=np.int64)
    j = np.ones((n, 1), dtype=np.int64) * np.arange(n)[None, :]
    fam = {}
    fam["const"] = np.full((n, n), N)
    fam["random"] = rng.integers(N, 2 * N + 1, size=(n, n))
    # column-constant alpha = 2/(1+x): lifts a planar bush (all lines meet one line of Z)
    fam["col_bush"] = np.rint(2 * N * N / (N + i)).astype(np.int64)
    # column-constant alpha from a planar two-scale (Kakeya-like) intercept pattern
    r = max(2, int(round(math.sqrt(N))))
    t = 1 + ((i // r) * (i % r) % r) / r  # intercept in [1,2)
    fam["col_twoscale"] = np.clip(np.rint(2 * N / t), N, 2 * N).astype(np.int64)
    # arithmetic labels
    fam["arith_ij"] = N + (i * j) % (N + 1)
    # hairbrush sector around p0 = (1/2, 1/2), alpha0 = 1: alpha = slope (where in [1,2]) else 1
    with np.errstate(divide="ignore", invalid="ignore"):
        sl = (j - N / 2) / (i - N / 2)
    hb = np.where((sl >= 1) & (sl <= 2), np.rint(N * sl), N)
    fam["hairbrush_sector"] = np.nan_to_num(hb, nan=N).astype(np.int64)
    return fam

def part_L(Ns):
    rng = np.random.default_rng(20261219)
    if 8 in Ns:
        c8 = count_I(8, np.full((9, 9), 8))
        log(f"L crosscheck const N=8 I={c8} (lane: 380 on an 8x8 or 9x9 grid?)")
    for N in Ns:
        out = []
        for name, K in families(N, rng).items():
            assert K.min() >= N and K.max() <= 2 * N
            I = count_I(N, K)
            d3 = I / N ** 3
            out.append(f"{name}={d3:.3f}({d3 / math.log(N) ** 2:.3f})")
        log(f"L N={N} I*delta^3 (and /log^2N): " + " ".join(out))

if __name__ == "__main__":
    ms = float(sys.argv[1]) if len(sys.argv) > 1 else 0
    log("START ref_check", time.strftime("%Y-%m-%d %H:%M:%S"))
    part_F(ms)
    part_L([8, 16, 32, 64, 96])
    log("RESULT ref_check done", time.strftime("%Y-%m-%d %H:%M:%S"))
