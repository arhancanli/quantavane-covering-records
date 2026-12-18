# Referee check for P-ROUTE-35 / P-ROUTE-36 (written by the referee, 18 Dec 2026; shares no code with route35/route36).
# Exact sparse polynomial algebra over F_p. Checks:
#  F  : Frobenius certificates C^p - C = sum h_i B_i for random circuits (bottom-up construction) + red.
#  K  : the claim's counter refutation (Thm 36.K) on random counting instances, exact identity + reds.
#  S  : an independent construction (outer refutation in virtual Boolean vars z_j, then substitution z_j := A_j).
#  E  : tiny ELGT-type instances over F_5: (i) f' = sum_j prod_i (1 - L_i^4) - beta, (ii) the LITERAL ELGT form with
#       ml(L_i^4), via a structured transfer certificate for L^4 - ml(L^4) (referee fix 36-1).
#  G  : Thm 35.G telescoping identity and grid vanishing over F_4, F_9, F_25 + red.
import random, sys, itertools, time
from collections import defaultdict

LOG = open(sys.argv[1], "w") if len(sys.argv) > 1 else sys.stdout
def log(*a):
    print(*a, file=LOG, flush=True)

class R:
    def __init__(s, p, n): s.p, s.n = p, n; s.Z = (0,) * n
    def c(s, v): v %= s.p; return {s.Z: v} if v else {}
    def x(s, i): e = [0] * s.n; e[i] = 1; return {tuple(e): 1}
    def add(s, *ps):
        r = defaultdict(int)
        for P in ps:
            for m, v in P.items(): r[m] += v
        return {m: v % s.p for m, v in r.items() if v % s.p}
    def sc(s, P, v): v %= s.p; return {m: (w * v) % s.p for m, w in P.items()} if v else {}
    def sub(s, P, Q): return s.add(P, s.sc(Q, -1))
    def mul(s, P, Q):
        if len(P) > len(Q): P, Q = Q, P
        r = defaultdict(int)
        for m1, c1 in P.items():
            for m2, c2 in Q.items():
                r[tuple(a + b for a, b in zip(m1, m2))] += c1 * c2
        return {m: v % s.p for m, v in r.items() if v % s.p}
    def prod(s, L):
        r = s.c(1)
        for P in L: r = s.mul(r, P)
        return r
    def pw(s, P, k):
        r = s.c(1)
        for _ in range(k): r = s.mul(r, P)
        return r
    def B(s, i): return s.sub(s.mul(s.x(i), s.x(i)), s.x(i))
    def ml(s, P): return s.add(*[{tuple(min(a, 1) for a in m): v} for m, v in P.items()]) if P else {}
    def ev(s, P, pt):
        t = 0
        for m, v in P.items():
            u = v
            for a, e in zip(pt, m): u = u * pow(a, e, s.p) % s.p
            t += u
        return t % s.p
    def certsum(s, h): return s.add(*[s.mul(h[i], s.B(i)) for i in range(s.n)])
    def zero_vec(s): return [{} for _ in range(s.n)]
    def vadd(s, a, b): return [s.add(u, v) for u, v in zip(a, b)]
    def vmul(s, P, a): return [s.mul(P, u) for u in a]

# ---------- circuits and Frobenius certificates (bottom-up form of Lemma 36.F) ----------
def frob(Rg, node, broken=False):
    """returns (P, cert) with sum cert_i B_i = P^p - P."""
    p = Rg.p; t = node[0]
    if t == 'x':
        i = node[1]; e = Rg.zero_vec(); e[i] = Rg.add(*[Rg.pw(Rg.x(i), k) for k in range(p - 1)]); return Rg.x(i), e
    if t == 'c': return Rg.c(node[1]), Rg.zero_vec()
    if t == '+':
        P, e = {}, Rg.zero_vec()
        for cf, ch in node[1]:
            Q, f = frob(Rg, ch, broken); P = Rg.add(P, Rg.sc(Q, cf)); e = Rg.vadd(e, [Rg.sc(u, cf) for u in f])
        return P, e
    kids = [frob(Rg, ch, broken) for ch in node[1]]
    Ps = [k[0] for k in kids]
    e = Rg.zero_vec()
    for k in range(len(kids)):
        left = Rg.prod([(Rg.pw(Ps[l], p) if not broken else Ps[l]) for l in range(k)])
        right = Rg.prod(Ps[k + 1:])
        e = Rg.vadd(e, Rg.vmul(Rg.mul(left, right), kids[k][1]))
    return Rg.prod(Ps), e

def rand_circ(rng, n, p, depth):
    if depth == 0 or rng.random() < 0.25:
        return ('x', rng.randrange(n)) if rng.random() < 0.85 else ('c', rng.randrange(p))
    k = rng.randint(2, 3)
    if rng.random() < 0.5: return ('+', [(rng.randrange(1, p), rand_circ(rng, n, p, depth - 1)) for _ in range(k)])
    return ('*', [rand_circ(rng, n, p, depth - 1) for _ in range(k)])

# ---------- syntactically Boolean pieces with certificates ----------
def bvar(Rg, i): e = Rg.zero_vec(); e[i] = Rg.c(1); return (Rg.x(i), e)
def bnot(Rg, a): return (Rg.sub(Rg.c(1), a[0]), a[1])
def band(Rg, L):
    P = Rg.prod([a[0] for a in L]); e = Rg.zero_vec()
    for k in range(len(L)):
        left = Rg.prod([Rg.mul(L[l][0], L[l][0]) for l in range(k)]); right = Rg.prod([a[0] for a in L[k + 1:]])
        e = Rg.vadd(e, Rg.vmul(Rg.mul(left, right), L[k][1]))
    return (P, e)
def bor(Rg, L): return bnot(Rg, band(Rg, [bnot(Rg, a) for a in L]))
def bmod(Rg, circ):
    M, fe = frob(Rg, circ)
    return (Rg.sub(Rg.c(1), Rg.pw(M, Rg.p - 1)), Rg.vmul(Rg.pw(M, Rg.p - 2), fe))

def rand_piece(Rg, rng, depth=2):
    n, p = Rg.n, Rg.p
    t = rng.random()
    if depth == 0 or t < 0.3: return bvar(Rg, rng.randrange(n))
    if t < 0.45: return bnot(Rg, rand_piece(Rg, rng, depth - 1))
    if t < 0.65: return band(Rg, [rand_piece(Rg, rng, depth - 1) for _ in range(2)])
    if t < 0.8: return bor(Rg, [rand_piece(Rg, rng, depth - 1) for _ in range(2)])
    return bmod(Rg, rand_circ(rng, n, p, 1))

# ---------- Thm 36.K counter construction (as written in the claim) ----------
def counter_refutation(Rg, A, E, w, beta):
    p = Rg.p; r = len(A)
    Rk = [{0}]
    for k in range(r): Rk.append(Rk[-1] | {(c + w[k]) % p for c in Rk[-1]})
    if beta % p in Rk[-1]: return None
    K = [Rg.c(0)]
    for k in range(r): K.append(Rg.add(K[-1], Rg.sc(A[k], w[k])))
    T = [Rg.c(0)]  # T_0 = K_0 - 0 = 0
    lam, Qv = [], []
    for k in range(1, r + 1):
        wk, Ak, Kp = w[k - 1], A[k - 1], K[k - 1]
        cs = sorted(Rk[k])
        def l(m, a): return Rg.add(Kp, Rg.sc(a, wk), Rg.c(-cs[m]))
        zero, one = Rg.c(0), Rg.c(1)
        Q = {}
        for m1 in range(len(cs)):
            for m2 in range(m1 + 1, len(cs)):
                t = Rg.c(wk * wk)
                for m in range(m1): t = Rg.mul(t, l(m, zero))
                for m in range(m1 + 1, m2): t = Rg.mul(t, l(m, one))
                for m in range(m2 + 1, len(cs)): t = Rg.mul(t, l(m, Ak))
                Q = Rg.add(Q, t)
        rho0 = Rg.prod([Rg.sub(Kp, Rg.c(c)) for c in cs if c not in Rk[k - 1]])
        rho1 = Rg.prod([Rg.sub(Kp, Rg.c(c)) for c in sorted({(c - wk) % p for c in Rk[k]}) if c not in Rk[k - 1]])
        lk = Rg.add(rho0, Rg.mul(Rg.sub(rho1, rho0), Ak))
        Tk = Rg.prod([Rg.sub(K[k], Rg.c(c)) for c in cs])
        rhs = Rg.add(Rg.mul(lk, T[-1]), Rg.mul(Rg.sub(Rg.mul(Ak, Ak), Ak), Q))
        if Rg.sub(Tk, rhs): raise AssertionError("step identity T_k fails")
        T.append(Tk); lam.append(lk); Qv.append(Q)
    f = Rg.sub(K[r], Rg.c(beta))
    X = Rg.prod([Rg.sub(K[r], Rg.c(c)) for c in range(p) if c not in Rk[r] and c != beta % p])
    h = Rg.zero_vec()
    for k in range(r):
        coef = Rg.mul(Qv[k], Rg.prod(lam[k + 1:]))
        h = Rg.vadd(h, Rg.vmul(Rg.sc(Rg.mul(X, coef), -1), E[k]))
    g = Rg.pw(f, p - 2)
    return f, g, h

# ---------- independent construction S: outer refutation in virtual vars, then substitution ----------
def outer_refutation(p, w, beta):
    r = len(w); Rz = R(p, r)
    vals = {}
    for a in itertools.product((0, 1), repeat=r):
        v = (sum(wi * ai for wi, ai in zip(w, a)) - beta) % p
        if v == 0: return None
        vals[a] = pow(v, p - 2, p)
    g = {}
    for S in itertools.product((0, 1), repeat=r):
        tot = 0
        for T in itertools.product((0, 1), repeat=r):
            if all(t <= s for t, s in zip(T, S)): tot += (-1) ** (sum(S) - sum(T)) * vals[T]
        if tot % p: g[S] = tot % p
    fz = Rz.add(*[Rz.sc(Rz.x(j), w[j]) for j in range(r)], Rz.c(-beta))
    rem = Rz.sub(Rz.c(1), Rz.mul(g, fz)); hz = Rz.zero_vec()
    while True:
        bad = [(m, v) for m, v in rem.items() if max(m) >= 2]
        if not bad: break
        m, v = bad[0]; j = next(i for i in range(r) if m[i] >= 2)
        q = list(m); q[j] -= 2; hz[j] = Rz.add(hz[j], {tuple(q): v})
        q2 = list(m); q2[j] -= 1
        rem = Rz.add(rem, {m: -v}, {tuple(q2): v})
    if rem: raise AssertionError("outer remainder nonzero")
    return g, hz

def subst(Rg, Pz, A):
    out = {}
    for m, v in Pz.items():
        t = Rg.c(v)
        for j, e in enumerate(m): t = Rg.mul(t, Rg.pw(A[j], e))
        out = Rg.add(out, t)
    return out

def subst_refutation(Rg, A, E, w, beta):
    o = outer_refutation(Rg.p, w, beta)
    if o is None: return None
    gz, hz = o
    g = subst(Rg, gz, A)
    h = Rg.zero_vec()
    for j in range(len(A)): h = Rg.vadd(h, Rg.vmul(subst(Rg, hz[j], A), E[j]))
    f = Rg.sub(Rg.add(*[Rg.sc(A[j], w[j]) for j in range(len(A))]), Rg.c(beta))
    return f, g, h

def is_refutation(Rg, f, g, h): return not Rg.sub(Rg.add(Rg.mul(g, f), Rg.certsum(h)), Rg.c(1))

def values(Rg, f):
    return {Rg.ev(f, a) for a in itertools.product((0, 1), repeat=Rg.n)}

def main():
    rng = random.Random(20261218)
    t0 = time.time()
    # F: Frobenius
    fok = fbad = red_caught = red_tot = 0
    for it in range(240):
        p = [2, 3, 5][it % 3]; n = rng.randint(2, 4); Rg = R(p, n)
        C = rand_circ(rng, n, p, 3)
        P, e = frob(Rg, C)
        if Rg.sub(Rg.certsum(e), Rg.sub(Rg.pw(P, p), P)): fbad += 1
        else: fok += 1
        Pb, eb = frob(Rg, C, broken=True)
        if Rg.sub(Rg.pw(P, p), Rg.mul(P, P)) and p > 2:  # red only meaningful when p-th powers differ from squares
            red_tot += 1
            if Rg.sub(Rg.certsum(eb), Rg.sub(Rg.pw(P, p), P)): red_caught += 1
    log(f"RESULT F frobenius ok={fok} bad={fbad} reds_caught={red_caught}/{red_tot}")
    # G: Thm 35.G
    gst = defaultdict(int)
    for p, q, n in [(2, 4, 3), (3, 9, 2), (5, 25, 2), (3, 9, 3)]:
        Rg = R(p, n); R1 = R(p, 1)
        W = R1.add(*[R1.pw(R1.x(0), k) for k in range(q - 1)])
        Wt = W if p == 2 else R1.mul(W, R1.sub(R1.c(1), R1.sc(R1.x(0), 2)))
        for variant in ('ok', 'red'):
            Wv = Wt if variant == 'ok' else W
            u = R1.sub(R1.c(1), Wv)
            # divide u by x^2 - x (univariate)
            coeffs = [u.get((k,), 0) for k in range(q + 1)]; Vq = [0] * (q + 1)
            for k in range(q, 1, -1):
                c = coeffs[k] % p
                if c: Vq[k - 2] = c; coeffs[k] -= c; coeffs[k - 1] += c
            remz = all(c % p == 0 for c in coeffs)
            if variant == 'red':
                gst['red_caught' if (not remz) else 'red_missed'] += 1; continue
            gst['div_ok' if remz else 'div_bad'] += 1
            def lift(Pu, i): return {tuple(m[0] if j == i else 0 for j in range(n)): v for m, v in Pu.items()}
            V = {(k,): Vq[k] % p for k in range(q + 1) if Vq[k] % p}
            P = Rg.add(*[Rg.mul({tuple(rng.randrange(2) for _ in range(n)): rng.randrange(1, p)}, Rg.B(i)) for i in range(n) for _ in range(2)])
            h = [Rg.prod([P, lift(V, i)] + [lift(Wt, j) for j in range(i)]) for i in range(n)]
            Pr = Rg.prod([P] + [lift(Wt, j) for j in range(n)])
            gst['tel_ok' if not Rg.sub(Rg.certsum(h), Rg.sub(P, Pr)) else 'tel_bad'] += 1
            # evaluate Pr on F_q^n: F_q = F_p[t]/(t^2 - nr) or F_4 = F_2[t]/(t^2+t+1)
            if p == 2: red = (1, 1)   # t^2 = t + 1
            else:
                nr = next(a for a in range(2, p) if pow(a, (p - 1) // 2, p) == p - 1); red = (0, nr)  # t^2 = nr
            def fm(a, b): return ((a[0] * b[0] + a[1] * b[1] * red[1]) % p, (a[0] * b[1] + a[1] * b[0] + a[1] * b[1] * red[0]) % p)
            def fpow(a, e):
                r_ = (1, 0)
                for _ in range(e): r_ = fm(r_, a)
                return r_
            els = [(a, b) for a in range(p) for b in range(p)]
            nz = 0
            for pt in itertools.product(els, repeat=n):
                tot = (0, 0)
                for m, v in Pr.items():
                    t_ = (v, 0)
                    for a, e in zip(pt, m): t_ = fm(t_, fpow(a, e))
                    tot = ((tot[0] + t_[0]) % p, (tot[1] + t_[1]) % p)
                nz += tot != (0, 0)
            gst['grid_vanish_ok' if nz == 0 else 'grid_vanish_bad'] += 1
    log("RESULT G grid " + " ".join(f"{k}={v}" for k, v in sorted(gst.items())))
    # E: ELGT-type tiny instance over F_5
    p = 5
    # variables: x1 x2 y1 y2 y3 | x3 x4 y4 y5 y6 ; L1 = x1*OR(y1,y2) + x2*OR(y1,y2)*y3 (shared OR factor), L2 similar
    Rg = R(p, 9)
    # piece 1: L1 = x0*y2 + x1*y2*y3 (shared atom y2); piece 2: L2 = x4*OR(y6,y7) + x5*OR(y6,y7)*y8 (shared OR atom)
    def mk_terms():
        Y2 = bvar(Rg, 2); Y3 = bvar(Rg, 3); X0 = bvar(Rg, 0); X1 = bvar(Rg, 1)
        F = bor(Rg, [bvar(Rg, 6), bvar(Rg, 7)]); Y8 = bvar(Rg, 8); X4 = bvar(Rg, 4); X5 = bvar(Rg, 5)
        return [[(1, [('X', X0), ('Y', Y2)]), (1, [('X', X1), ('Y', Y2), ('Y', Y3)])],
                [(1, [('X', X4), ('F', F)]), (1, [('X', X5), ('F', F), ('Y', Y8)])]]
    def Lpoly(terms): return Rg.add(*[Rg.sc(Rg.prod([a[1][0] for a in t]), c) for c, t in terms])
    OR = ('+', [(1, ('c', 1)), (p - 1, ('*', [('+', [(1, ('c', 1)), (p - 1, ('x', 6))]), ('+', [(1, ('c', 1)), (p - 1, ('x', 7))])]))])
    C1 = ('+', [(1, ('*', [('x', 0), ('x', 2)])), (1, ('*', [('x', 1), ('x', 2), ('x', 3)]))])
    C2 = ('+', [(1, ('*', [('x', 4), OR])), (1, ('*', [('x', 5), OR, ('x', 8)]))])
    est = defaultdict(int)
    for (w, beta) in [([1, 1], 3), ([1, 1], 4), ([1, 2], 4), ([2, 2], 1)]:
        Ls = mk_terms()
        Lp = [Lpoly(t) for t in Ls]
        mods = [bmod(Rg, C1), bmod(Rg, C2)]
        A = [m[0] for m in mods]; E = [m[1] for m in mods]
        assert not Rg.sub(A[0], Rg.sub(Rg.c(1), Rg.pw(Lp[0], p - 1)))
        f = Rg.sub(Rg.add(*[Rg.sc(A[j], w[j]) for j in range(2)]), Rg.c(beta))
        if 0 in values(Rg, f): est['sat_skipped'] += 1; continue
        res = counter_refutation(Rg, A, E, w, beta)
        okK = res is not None and is_refutation(Rg, *res)
        res2 = subst_refutation(Rg, A, E, w, beta)
        okS = res2 is not None and is_refutation(Rg, *res2)
        est['Kprime_ok' if okK else 'Kprime_bad'] += 1; est['Sprime_ok' if okS else 'Sprime_bad'] += 1
        # literal ELGT form: N_i = ml(L_i^{p-1}); structured transfer certificate for D_i = L_i^{p-1} - N_i
        f_lit_parts, D_certs, Ns = [], [], []
        for terms, L in zip(Ls, Lp):
            Nstruct, cert = {}, Rg.zero_vec()
            for tup in itertools.product(range(len(terms)), repeat=p - 1):
                atoms = {}
                for ti in tup:
                    for nm, a in terms[ti][1]:
                        key = (nm, tuple(sorted(a[0].items())))
                        atoms.setdefault(key, [a, 0]); atoms[key][1] += 1
                coef = 1
                for ti in tup: coef = coef * terms[ti][0] % p
                items = list(atoms.values())
                Nstruct = Rg.add(Nstruct, Rg.sc(Rg.prod([a[0] for a, k in items]), coef))
                # prod a^k - prod a = sum_idx [prod_{<idx} a] (a^k - a) [prod_{>idx} a^k]
                for idx, (a, k) in enumerate(items):
                    if k < 2: continue
                    left = Rg.prod([b[0] for b, _ in items[:idx]]); right = Rg.prod([Rg.pw(b[0], kk) for b, kk in items[idx + 1:]])
                    geo = Rg.add(*[Rg.pw(a[0], j) for j in range(k - 1)])
                    cert = Rg.vadd(cert, Rg.vmul(Rg.sc(Rg.prod([left, geo, right]), coef), a[1]))
            Nml = Rg.ml(Rg.pw(L, p - 1))
            est['N_struct_eq_ml' if not Rg.sub(Nstruct, Nml) else 'N_struct_ne_ml'] += 1
            est['Dcert_ok' if not Rg.sub(Rg.certsum(cert), Rg.sub(Rg.pw(L, p - 1), Nml)) else 'Dcert_bad'] += 1
            Ns.append(Nml); D_certs.append(cert)
        f_lit = Rg.sub(Rg.add(*[Rg.sc(Rg.sub(Rg.c(1), Ns[j]), w[j]) for j in range(2)]), Rg.c(beta))
        est['flit_multilinear' if not Rg.sub(f_lit, Rg.ml(f_lit)) else 'flit_not_ml'] += 1
        # Delta = f' - f_lit = sum_j w_j (N_j - L_j^{p-1}) = -sum_j w_j D_j
        if res is not None:
            fK, gK, hK = res
            dcert = Rg.zero_vec()
            for j in range(2): dcert = Rg.vadd(dcert, [Rg.sc(u, -w[j]) for u in D_certs[j]])
            h_lit = Rg.vadd(hK, Rg.vmul(gK, dcert))
            est['lit_ok' if is_refutation(Rg, f_lit, gK, h_lit) else 'lit_bad'] += 1
            est['lit_red_caught' if not is_refutation(Rg, f_lit, gK, hK) else 'lit_red_missed'] += 1
        est['max_terms_h'] = max(est['max_terms_h'], max(len(u) for u in res[2]) if res else 0)
    log("RESULT E elgt_type " + " ".join(f"{k}={v}" for k, v in sorted(est.items())))
    # K and S on random counting instances
    st = defaultdict(int)
    for it in range(300):
        p = [3, 5, 7][it % 3]; n = rng.randint(2, 4); Rg = R(p, n)
        r = rng.randint(1, min(3, p - 1))
        pieces = [rand_piece(Rg, rng) for _ in range(r)]
        if max(len(a[0]) for a in pieces) > 40 or sum(len(a[0]) for a in pieces) > 80: st['skipped_big'] += 1; continue
        bool_ok = all(not Rg.sub(Rg.certsum(e), Rg.sub(Rg.mul(A, A), A)) for A, e in pieces)
        st['bool_ok' if bool_ok else 'bool_bad'] += 1
        A = [a[0] for a in pieces]; E = [a[1] for a in pieces]
        w = [rng.randrange(1, p) if rng.random() < 0.7 else 1 for _ in range(r)]
        for beta in range(p):
            f = Rg.sub(Rg.add(*[Rg.sc(A[j], w[j]) for j in range(r)]), Rg.c(beta))
            sat = 0 in values(Rg, f)
            res = counter_refutation(Rg, A, E, w, beta)
            if res is not None:
                ok = is_refutation(Rg, *res)
                st['K_ok' if ok else 'K_bad'] += 1
                if sat: st['K_on_sat(should be 0)'] += 1
                # red: perturb one coefficient of h
                f_, g_, h_ = res; i = rng.randrange(n); h2 = list(h_); h2[i] = Rg.add(h2[i], Rg.c(1))
                st['K_red_caught' if not is_refutation(Rg, f_, g_, h2) else 'K_red_missed'] += 1
            res2 = subst_refutation(Rg, A, E, w, beta)
            if res2 is not None:
                st['S_ok' if is_refutation(Rg, *res2) else 'S_bad'] += 1
            if sat and res is None:
                # red: force the counter algebra with beta inside the reachable set (must fail)
                g = Rg.pw(f, p - 2)
                st['sat_red_ok'] += 1 if Rg.sub(Rg.c(1), Rg.mul(g, f)) and Rg.ev(Rg.sub(Rg.c(1), Rg.mul(g, f)), next(a for a in itertools.product((0, 1), repeat=n) if Rg.ev(f, a) == 0)) else 0
            if not sat and res is None: st['unsat_but_beta_in_formal_R'] += 1
    log("RESULT KS " + " ".join(f"{k}={v}" for k, v in sorted(st.items())))
    log(f"DONE seconds={time.time() - t0:.1f}")

main()
