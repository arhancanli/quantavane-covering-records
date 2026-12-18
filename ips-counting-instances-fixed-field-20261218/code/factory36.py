"""FACTORY D2-IPS36 (P-ROUTE-36), program A.
Part 1: Thm 36.K certificates. Random 'counting' instances f = sum_j w_j A_j - beta over F_p, A_j syntactically
  Boolean (arithmetized AC0[p] gates: VAR, NOT, AND, OR, MOD-indicator 1-(sum c a - t)^{p-1}). For every beta outside
  the actual value set (brute force on the cube): if beta is outside the FORMAL reachable set, build the explicit
  non-multilinear IPS_LIN refutation (g = f^{p-2}, h from Lemmas 36.B/36.F + streaming) and check
  g f + sum h_i B_i = 1 EXACTLY (sparse expansion). Otherwise the instance is a SURVIVOR (unsat, template not applicable).
Part 2: lower-bound measures on all small BIM certificates (exhaustive h of degree <= 1): Koszul invariance per fibre
  and rank correlation with the fibre's minimum cost.
Usage: python -I factory36.py OUTDIR SEED
"""
import json, os, random, shutil, signal, sys, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from poly import *  # noqa

OUT = sys.argv[1]
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 1
os.makedirs(OUT, exist_ok=True)
LOG = open(os.path.join(OUT, 'factory.log'), 'a')


def log(*a):
    s = ' '.join(str(x) for x in a)
    LOG.write(s + '\n'); LOG.flush()


def _alarm(*a):
    raise TooBig('timeout')


signal.signal(signal.SIGALRM, _alarm)


def disk_ok():
    return shutil.disk_usage(OUT).free > 1.5e9


# ---------------- Part 1 -----------------
def node_eval(nd, n, p):
    """returns (value poly v, cert {i: h_i}) with v^2 - v = sum_i h_i B_i"""
    t = nd[0]
    if t == 'V':
        return var(nd[1], p), {nd[1]: {0: 1}}
    if t == 'N':
        v, c = node_eval(nd[1], n, p)
        return sub({0: 1}, v, p), c
    if t == 'A':
        kids = [node_eval(k, n, p) for k in nd[1]]
        vals = [k[0] for k in kids]
        cert = {}
        for k in range(len(kids)):
            mult = prod([mul(vals[l], vals[l], p) for l in range(k)] + vals[k + 1:], p)
            for i, h in kids[k][1].items():
                cert[i] = add(cert.get(i, {}), mul(mult, h, p), p)
        return prod(vals, p), cert
    if t == 'O':  # OR = NOT AND NOT
        return node_eval(('N', ('A', [('N', k) for k in nd[1]])), n, p)
    if t == 'M':  # MOD indicator E = 1 - (sum c_k a_k - tt)^{p-1}
        _, kids_c, tt = nd
        kids = [(node_eval(k, n, p), c) for k, c in kids_c]
        M = const(-tt, p)
        for (v, _), c in kids:
            M = add(M, scal(v, c, p), p)
        # M^p - M = sum c (a^p - a),  a^p - a = (a^2 - a)(1 + a + ... + a^{p-2})
        cert = {}
        for (v, ce), c in kids:
            geo = {}
            q = {0: 1}
            for _ in range(p - 1):
                geo = add(geo, q, p); q = mul(q, v, p)
            for i, h in ce.items():
                cert[i] = add(cert.get(i, {}), scal(mul(geo, h, p), c, p), p)
        Mp2 = power(M, p - 2, p)
        cert = {i: mul(Mp2, h, p) for i, h in cert.items()}  # E^2 - E = M^{p-2}(M^p - M)
        E = sub({0: 1}, mul(Mp2, M, p), p)
        return E, cert
    raise ValueError(t)


def rand_node(rng, n, p, depth):
    if depth == 0 or rng.random() < 0.3:
        v = ('V', rng.randrange(n))
        return ('N', v) if rng.random() < 0.4 else v
    t = rng.choice('AOM' if p > 2 else 'AO')
    k = rng.choice([1, 2]) if t == 'M' else 2
    kids = [rand_node(rng, n, p, depth - 1) for _ in range(k)]
    if t == 'M':
        return ('M', [(c, rng.randrange(1, p)) for c in kids], rng.randrange(p))
    return (t, kids)


def cube_vals(v, n, p):
    return [evalcube(v, pt, p) for pt in itertools.product([0, 1], repeat=n)]


def build_refutation(As, ws, beta, n, p):
    """As: list of (value, cert). Returns g, h (list of n polys), f; raises if beta in formal reachable set."""
    R = [{0}]
    for w in ws:
        R.append(R[-1] | {(c + w) % p for c in R[-1]})
    if beta % p in R[-1]:
        return None
    K = [{}]
    for (v, _), w in zip(As, ws):
        K.append(add(K[-1], scal(v, w, p), p))
    f = sub(K[-1], const(beta, p), p)
    g = power(f, p - 2, p)
    r = len(As)
    Qs, lams = [], []
    for k in range(1, r + 1):
        Kp = K[k - 1]; w = ws[k - 1]; v = As[k - 1][0]
        # Phi(a) = prod_{c in R_k} (Kp - c + w a) as list of coefficient polys in a
        Phi = [{0: 1}]
        for c in sorted(R[k]):
            lin0 = sub(Kp, const(c, p), p)
            new = [{} for _ in range(len(Phi) + 1)]
            for d, co in enumerate(Phi):
                new[d] = add(new[d], mul(co, lin0, p), p)
                new[d + 1] = add(new[d + 1], scal(co, w, p), p)
            Phi = new
        # divide by a^2 - a: Phi = (a^2 - a) Q(a) + r0 + r1 a
        rem = [dict(c) for c in Phi]
        Q = [{} for _ in range(max(1, len(rem) - 2))]
        for d in range(len(rem) - 1, 1, -1):
            lc = rem[d]
            if lc:
                Q[d - 2] = add(Q[d - 2], lc, p)
                rem[d] = {}
                rem[d - 1] = add(rem[d - 1], lc, p)  # a^d = a^{d-2}(a^2 - a) + a^{d-1}
        r0, r1 = rem[0], rem[1]
        # lambda_k = (r0 + r1 A)/T_{k-1}: computed directly as rho0 + (rho1 - rho0) A
        rho0 = prod([sub(Kp, const(c, p), p) for c in sorted(R[k] - R[k - 1])], p)
        S1 = {(c - w) % p for c in R[k]}
        rho1 = prod([sub(Kp, const(c, p), p) for c in sorted(S1 - R[k - 1])], p)
        lam = add(rho0, mul(sub(rho1, rho0, p), v, p), p)
        QA = {}
        Apow = {0: 1}
        for d in range(len(Q)):
            QA = add(QA, mul(Q[d], Apow, p), p); Apow = mul(Apow, v, p)
        Qs.append(QA); lams.append(lam)
    extra = prod([sub(K[-1], const(c, p), p) for c in range(p) if c not in R[-1] and c != beta % p], p)
    h = [{} for _ in range(n)]
    suffix = {0: 1}
    for k in range(r, 0, -1):
        coef = mul(scal(extra, -1, p), mul(Qs[k - 1], suffix, p), p)
        for i, hc in As[k - 1][1].items():
            h[i] = add(h[i], mul(coef, hc, p), p)
        suffix = mul(suffix, lams[k - 1], p)
    return f, g, h


def check_identity(f, g, h, n, p):
    tot = mul(g, f, p)
    for i in range(n):
        tot = add(tot, mul(h[i], boolax(i, p), p), p)
    return tot == {0: 1}


def part1(rng, budget_s, certf):
    gen = surv = ok = bad = toobig = stored = 0
    t0 = time.time()
    specs = []
    for p, n in [(7, 5), (11, 8), (5, 3)]:  # explicit subset-sum instances sum x_i - beta, beta out of range
        specs.append(('subsetsum', p, n, [('V', i) for i in range(n)], [1] * n))
    while time.time() - t0 < budget_s and disk_ok():
        if specs:
            name, p, n, nodes, ws = specs.pop(0)
        else:
            p = rng.choice([3, 5, 5, 7])
            n = rng.randint(3, 6)
            r = rng.randint(1, max(1, p - 2))
            nodes = [rand_node(rng, n, p, rng.choice([1, 2])) for _ in range(r)]
            ws = [rng.randrange(1, p) for _ in range(r)]
            name = 'knap'
        signal.alarm(60)
        try:
            As = [node_eval(nd, n, p) for nd in nodes]
            # Lemma 36.B check: v^2 - v == sum cert_i B_i
            for v, c in As:
                lhs = sub(mul(v, v, p), v, p)
                rhs = {}
                for i, hh in c.items():
                    rhs = add(rhs, mul(hh, boolax(i, p), p), p)
                if lhs != rhs:
                    log('BAD lemma36B', name, p, n, nodes); bad += 1
            cv = [cube_vals(v, n, p) for v, _ in As]
            actual = {sum(w * col[t] for w, col in zip(ws, cv)) % p for t in range(2 ** n)}
            for beta in range(p):
                if beta in actual:
                    continue
                gen += 1
                res = build_refutation(As, ws, beta, n, p)
                if res is None:
                    surv += 1
                    log('SURVIVOR', json.dumps({'p': p, 'n': n, 'nodes': nodes, 'w': ws, 'beta': beta}))
                    SURV.append((p, n, nodes, ws, beta))
                    continue
                f, g, h = res
                if max([maxdeg(x, n) for x in h + [g, f]]) > 200:
                    toobig += 1; continue
                good = check_identity(f, g, h, n, p)
                ok += good; bad += (not good)
                size = sum(len(x) for x in h) + len(g)
                log('CERT', name, 'p=%d n=%d r=%d beta=%d ok=%s terms=%d' % (p, n, len(ws), beta, good, size))
                if stored < 80 and (size < 60000 or name == 'subsetsum'):
                    certf.write(json.dumps({'p': p, 'n': n, 'name': name, 'beta': beta, 'f': tojson(f, n),
                                            'g': tojson(g, n), 'h': [tojson(x, n) for x in h]}) + '\n')
                    stored += 1
        except TooBig:
            toobig += 1
        finally:
            signal.alarm(0)
    return gen, surv, ok, bad, toobig, stored


# ---------------- Part 2 -----------------
def rank_mod(rows, p):
    rows = [r[:] for r in rows]
    rk = 0
    ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if rows[i][c] % p), None)
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][c], p - 2, p)
        rows[rk] = [(x * inv) % p for x in rows[rk]]
        for i in range(len(rows)):
            if i != rk and rows[i][c] % p:
                fct = rows[i][c]
                rows[i] = [(a - fct * b) % p for a, b in zip(rows[i], rows[rk])]
        rk += 1
    return rk


def deriv(a, i, n, p):
    r = {}
    for m, c in a.items():
        e = (m >> (SH * i)) & MASK
        if e and (e * c) % p:
            r[m - (1 << (SH * i))] = (e * c) % p
    return r


def span_dim(polys, p):
    mons = sorted({m for q in polys for m in q})
    if not mons:
        return 0
    return rank_mod([[q.get(m, 0) for m in mons] for q in polys], p)


def nisan_rank(a, S, n, p):
    if not a:
        return 0
    maskS = sum(MASK << (SH * i) for i in S)
    rowsk, colsk = {}, {}
    ent = {}
    for m, c in a.items():
        u, v = m & maskS, m & ~maskS
        rowsk.setdefault(u, len(rowsk)); colsk.setdefault(v, len(colsk))
        ent[(rowsk[u], colsk[v])] = c
    M = [[0] * len(colsk) for _ in rowsk]
    for (i, j), c in ent.items():
        M[i][j] = c
    return rank_mod(M, p)


def canonical(P, order, n, p):
    """lex-canonical BIM representation: sequential multilinearization (divided differences)."""
    cur = P
    h = [{} for _ in range(n)]
    for i in order:
        P0 = subst_var(cur, i, {}, n, p)
        P1 = subst_var(cur, i, {0: 1}, n, p)
        xi = var(i, p)
        L = add(mul(P0, sub({0: 1}, xi, p), p), mul(P1, xi, p), p)
        D = sub(cur, L, p)
        # divide D by B_i = x_i^2 - x_i (exact): treat as polynomial in x_i
        q = {}
        rem = dict(D)
        while rem:
            m = max(rem, key=lambda mm: (mm >> (SH * i)) & MASK)
            e = (m >> (SH * i)) & MASK
            if e < 2:
                raise ValueError('nonexact')
            c = rem[m]
            t = {m - (2 << (SH * i)): c}
            q = add(q, t, p)
            rem = sub(rem, mul(t, boolax(i, p), p), p)
        h[i] = q
        cur = L
    assert not cur
    return h


def measures_P(P, h, n, p):
    out = {}
    out['P_terms'] = len(P)
    out['P_pd1'] = span_dim([deriv(P, i, n, p) for i in range(n)], p)
    out['P_pd2'] = span_dim([deriv(deriv(P, i, n, p), j, n, p) for i in range(n) for j in range(i, n)], p)
    out['P_nisan_max'] = max(nisan_rank(P, S, n, p) for k in range(1, n) for S in itertools.combinations(range(n), k))
    out['cubeval_support'] = sum(1 for i in range(n) for pt in itertools.product([0, 1], repeat=n)
                                 if evalcube(h[i], pt, p))
    cans = [canonical(P, list(o), n, p) for o in itertools.permutations(range(n))]
    out['can_terms_min'] = min(sum(len(x) for x in c) for c in cans)
    out['can_terms_lex'] = sum(len(x) for x in cans[0])
    out['can_nisan_lex'] = sum(nisan_rank(x, [0], n, p) for x in cans[0])
    return out


def measures_raw(h, n, p):
    return {'raw_terms': sum(len(x) for x in h),
            'raw_pd1': span_dim([deriv(x, i, n, p) for x in h for i in range(n)], p),
            'raw_coefrank': span_dim(h, p)}


def part2(rng):
    gen = surv = 0
    for p, n, nbase in [(2, 2, None), (3, 2, 1500), (5, 2, 1500), (2, 3, 1500), (3, 3, 800)]:
        if not disk_ok():
            break
        mons = [m for m in range(1 << (SH * n)) if all(((m >> (SH * i)) & MASK) <= 2 for i in range(n))
                and sum((m >> (SH * i)) & MASK for i in range(n)) <= 2]
        fib = {}

        def put(h):
            P = {}
            for i in range(n):
                P = add(P, mul(h[i], boolax(i, p), p), p)
            fib.setdefault(tuple(sorted(P.items())), []).append((sum(len(x) for x in h), h))
        if nbase is None:
            tot = p ** (len(mons) * n)
            for tup in itertools.product(itertools.product(range(p), repeat=len(mons)), repeat=n):
                put([{m: c for m, c in zip(mons, cs) if c} for cs in tup])
        else:
            tot = 'koszul-sample%d' % nbase
            lin = [0] + [1 << (SH * i) for i in range(n)]
            for _ in range(nbase):
                h0 = [{m: rng.randrange(1, p) for m in rng.sample(mons, rng.randint(0, 3))} for _ in range(n)]
                put(h0)
                for _ in range(6):
                    h = [dict(x) for x in h0]
                    i, j = rng.sample(range(n), 2)
                    rr = {m: rng.randrange(1, p) for m in rng.sample(lin, rng.randint(1, 2))}
                    h[i] = add(h[i], mul(rr, boolax(j, p), p), p)
                    h[j] = sub(h[j], mul(rr, boolax(i, p), p), p)
                    put(h)
        # measures
        rowsP = []
        inv_fail = {}
        for key, lst in fib.items():
            P = dict(key)
            lst.sort(key=lambda t: t[0])
            mc = lst[0][0]
            mp = measures_P(P, lst[0][1], n, p)
            # invariance of cube-value support: recompute on another member of the fibre
            for cost, h in lst[1:3]:
                cv = sum(1 for i in range(n) for pt in itertools.product([0, 1], repeat=n) if evalcube(h[i], pt, p))
                if cv != mp['cubeval_support']:
                    inv_fail['cubeval_support'] = inv_fail.get('cubeval_support', 0) + 1
            raws = [measures_raw(h, n, p) for _, h in lst[:4]]
            for k in raws[0]:
                if len({r[k] for r in raws}) > 1:
                    inv_fail[k] = inv_fail.get(k, 0) + 1
            mp.update({k: min(r[k] for r in raws) for k in raws[0]})
            rowsP.append((mc, mp))
        names = list(rowsP[0][1].keys())
        for nm in names:
            gen += 1
            xs = [r[1][nm] for r in rowsP]; ys = [r[0] for r in rowsP]
            rho = spearman(xs, ys)
            # soundness proxy: best constant c with c*nu <= mincost on every fibre
            ratios = [y / x for x, y in zip(xs, ys) if x]
            c = min(ratios) if ratios else 0
            strength = max(c * x / y for x, y in zip(xs, ys) if y) if ratios else 0
            invariant = nm not in inv_fail
            s = invariant and rho >= 0.6
            surv += s
            log('MEASURE p=%d n=%d fibres=%d space=%s %s invariant=%s(fails=%d) spearman=%.3f c=%.3f maxtight=%.3f %s'
                % (p, n, len(rowsP), tot, nm, invariant,
                   inv_fail.get(nm, 0), rho, c, strength, 'SURVIVOR' if s else 'killed'))
    return gen, surv


def spearman(xs, ys):
    def rk(v):
        o = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
                j += 1
            for k in range(i, j + 1):
                r[o[k]] = (i + j) / 2
            i = j + 1
        return r
    a, b = rk(xs), rk(ys)
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = (sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b)) ** 0.5
    return num / den if den else 0.0

# ---------------- Part 3: INVENT 36.I block streaming (value automaton over variable-disjoint blocks) -------------
SURV = []


def node_vars(nd):
    if nd[0] == 'V':
        return {nd[1]}
    if nd[0] == 'N':
        return node_vars(nd[1])
    if nd[0] in 'AO':
        return set().union(*[node_vars(k) for k in nd[1]])
    return set().union(*[node_vars(k) for k, _ in nd[1]])


def build_block_refutation(blocks, beta, n, p):
    """blocks: list of (V poly, value set S, cert {i: h_i} of Z_S(V) = prod_{v in S}(V - v))."""
    R = [{0}]
    for _, S, _ in blocks:
        R.append({(a + b) % p for a in R[-1] for b in S})
    if beta % p in R[-1]:
        return None
    K = [{}]
    for V, _, _ in blocks:
        K.append(add(K[-1], V, p))
    f = sub(K[-1], const(beta, p), p)
    g = power(f, p - 2, p)
    Qs, lams = [], []
    for k in range(1, len(blocks) + 1):
        Kp = K[k - 1]; V, S, _ = blocks[k - 1]; S = sorted(S)
        Phi = [{0: 1}]
        for c in sorted(R[k]):
            lin0 = sub(Kp, const(c, p), p)
            new = [{} for _ in range(len(Phi) + 1)]
            for d, co in enumerate(Phi):
                new[d] = add(new[d], mul(co, lin0, p), p)
                new[d + 1] = add(new[d + 1], co, p)
            Phi = new
        Z = [1]
        for v in S:  # Z(V) = prod (V - v), constant coefficients
            Z = [((Z[d - 1] if d else 0) - v * (Z[d] if d < len(Z) else 0)) % p for d in range(len(Z) + 1)]
        m = len(S)
        rem = [dict(c) for c in Phi]
        Q = [{} for _ in range(max(1, len(rem) - m))]
        for d in range(len(rem) - 1, m - 1, -1):
            lc = rem[d]
            if lc:
                Q[d - m] = add(Q[d - m], lc, p)
                for t in range(m + 1):
                    rem[d - m + t] = sub(rem[d - m + t], scal(lc, Z[t], p), p)
        lam = {}
        for v in S:
            rho = prod([sub(Kp, const(c, p), p) for c in sorted({(c - v) % p for c in R[k]} - R[k - 1])], p)
            Lv = {0: 1}
            for u in S:
                if u != v:
                    Lv = mul(Lv, scal(sub(V, const(u, p), p), pow((v - u) % p, p - 2, p), p), p)
            lam = add(lam, mul(rho, Lv, p), p)
        QV = {}; Vp = {0: 1}
        for d in range(len(Q)):
            QV = add(QV, mul(Q[d], Vp, p), p); Vp = mul(Vp, V, p)
        Qs.append(QV); lams.append(lam)
    extra = prod([sub(K[-1], const(c, p), p) for c in range(p) if c not in R[-1] and c != beta % p], p)
    h = [{} for _ in range(n)]
    suffix = {0: 1}
    for k in range(len(blocks), 0, -1):
        coef = mul(scal(extra, -1, p), mul(Qs[k - 1], suffix, p), p)
        for i, hc in blocks[k - 1][2].items():
            h[i] = add(h[i], mul(coef, hc, p), p)
        suffix = mul(suffix, lams[k - 1], p)
    return f, g, h


def part3(certf):
    killed = still = bad = big = 0
    maxblock = []
    for p, n, nodes, ws, beta in SURV[:int(os.environ.get('P3_MAX', '1500'))]:
        if not disk_ok():
            break
        signal.alarm(20)
        try:
            vs = [node_vars(nd) for nd in nodes]
            comp = list(range(len(nodes)))
            def fnd(a):
                while comp[a] != a:
                    a = comp[a]
                return a
            for a in range(len(nodes)):
                for b in range(a):
                    if vs[a] & vs[b]:
                        comp[fnd(a)] = fnd(b)
            groups = {}
            for a in range(len(nodes)):
                groups.setdefault(fnd(a), []).append(a)
            blocks = []
            for grp in groups.values():
                V = {}
                for a in grp:
                    V = add(V, scal(node_eval(nodes[a], n, p)[0], ws[a], p), p)
                S = set(cube_vals(V, n, p))
                Zp = prod([sub(V, const(v, p), p) for v in sorted(S)], p)
                hc = canonical(Zp, list(range(n)), n, p)
                blocks.append((V, S, {i: x for i, x in enumerate(hc) if x}))
                maxblock.append(len(set().union(*[vs[a] for a in grp])))
            res = build_block_refutation(blocks, beta, n, p)
            if res is None:
                still += 1; log('P3 STILL', p, n, beta); continue
            f, g, h = res
            good = check_identity(f, g, h, n, p)
            killed += good; bad += not good
            log('P3 CERT p=%d n=%d blocks=%d beta=%d ok=%s terms=%d' % (p, n, len(blocks), beta, good,
                                                                       sum(len(x) for x in h)))
            if good and killed <= 30:
                certf.write(json.dumps({'p': p, 'n': n, 'name': 'block', 'beta': beta, 'f': tojson(f, n),
                                        'g': tojson(g, n), 'h': [tojson(x, n) for x in h]}) + '\n')
        except TooBig:
            big += 1
        finally:
            signal.alarm(0)
    log('PART3 INVENT36I survivors_in=%d killed=%d still=%d bad=%d toobig=%d max_block_vars=%s' %
        (len(SURV), killed, still, bad, big, max(maxblock) if maxblock else 0))
    return killed, still, bad


if __name__ == '__main__':
    rng = random.Random(SEED)
    log('START factory D2-IPS36', time.strftime('%Y-%m-%d %H:%M:%S'), 'seed', SEED)
    with open(os.path.join(OUT, 'certs.jsonl'), 'w') as cf:
        g1, s1, ok, bad, tb, st = part1(rng, float(os.environ.get('P1_SECONDS', '900')), cf)
    log('PART1 generated=%d survivors=%d certs_ok=%d certs_bad=%d toobig=%d stored=%d' % (g1, s1, ok, bad, tb, st))
    with open(os.path.join(OUT, 'certs_block.jsonl'), 'w') as cf:
        k3, st3, b3 = part3(cf)
    g2, s2 = part2(rng)
    log('PART2 measures generated=%d survivors=%d' % (g2, s2))
    log('RESULT factory D2-IPS36 generated=%d survivors=%d certs_ok=%d certs_bad=%d invent_killed=%d invent_still=%d invent_bad=%d'
        % (g1 + g2, st3 + s2, ok, bad, k3, st3, b3),
        time.strftime('%Y-%m-%d %H:%M:%S'))
