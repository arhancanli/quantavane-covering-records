# chk_k35_ms.py -- independent check of K-35 c_0, c_1, c_2 (mod p^2, and mod p^3) for L_p(389a1, T).
# Own modular symbols for Gamma0(389) from Manin symbols + Merel Heilbronn matrices (no shared table, no shared code),
# then plain Riemann sums of the MTT measure at level p^k (k = 4: c_j mod p^3).
# Usage: python -I chk_k35_ms.py [red]   (red = perturb the symbol by a non-eigen vector; c0/c1 must break)
import sys, math, time
N = 389
Q = (1 << 61) - 1  # prime modulus for exact linear algebra
RED = 'red' in sys.argv[1:]
t0 = time.time()

def p1(c, d):
    c %= N; d %= N
    if c == 0:
        return N  # (0:1)
    return d * pow(c, -1, N) % N  # (1:x)
def p1rep(i):
    return (0, 1) if i == N else (1, i)
M = N + 1
# signed union-find: x = sgn * root
par = list(range(M)); sg = [1] * M; dead = set()
def find(x):
    s = 1
    while par[x] != x:
        s *= sg[x]; x = par[x]
    return x, s
def union(x, y, s):  # impose x = s*y
    rx, sx = find(x); ry, sy = find(y)
    if rx == ry:
        if sx != s * sy: dead.add(rx)
        return
    par[rx] = ry; sg[rx] = sx * s * sy  # rx = sx*x = sx*s*y = sx*s*sy*ry
for i in range(M):
    c, d = p1rep(i)
    union(i, p1(d, -c), -1)   # x + xS = 0
    union(i, p1(-c, d), 1)    # x = x* (plus quotient)
deadroots = set(find(r)[0] for r in dead)
roots = sorted(set(find(i)[0] for i in range(M)) - deadroots)
col = {r: j for j, r in enumerate(roots)}
def vec(i):  # phi(i) as {col: coeff}
    r, s = find(i)
    return {} if r in deadroots else {col[r]: s}
def heil(l):
    H = []
    for a in range(1, l + 1):
        for d in range(1, l + 1):
            for b in range(0, a):
                for c in range(0, d):
                    if a * d - b * c == l: H.append((a, b, c, d))
    return H
AP = {2: -2, 3: -2, 5: -3, 7: -5, 11: -4, 13: -3}
rows = []
def addrow(dct):
    dct = {k: v % Q for k, v in dct.items() if v % Q}
    if dct: rows.append(dct)
for i in range(M):
    c, d = p1rep(i)
    r = {}
    for j in (i, p1(d, -c - d), p1(-c - d, c)):  # x + xT + xT^2
        for k, v in vec(j).items(): r[k] = r.get(k, 0) + v
    addrow(r)
for l in (2, 3, 5):
    H = heil(l)
    for i in range(M):
        c, d = p1rep(i)
        r = {}
        for (a, b, cc, dd) in H:
            for k, v in vec(p1(c * a + d * cc, c * b + d * dd)).items(): r[k] = r.get(k, 0) + v
        for k, v in vec(i).items(): r[k] = r.get(k, 0) - AP[l] * v
        addrow(r)
n = len(roots)
# nullspace mod Q
piv = {}  # pivot col -> row(dict) normalised
for r in rows:
    r = dict(r)
    for pc in list(piv):
        pass
    # reduce
    changed = True
    while True:
        ks = [k for k in r if k in piv]
        if not ks: break
        k = ks[0]; f = r[k]; pr = piv[k]
        for kk, vv in pr.items():
            r[kk] = (r.get(kk, 0) - f * vv) % Q
            if r[kk] == 0: del r[kk]
    if not r: continue
    k = min(r); inv = pow(r[k], -1, Q)
    r = {kk: vv * inv % Q for kk, vv in r.items()}
    # eliminate k from existing pivots
    for pk, pr in piv.items():
        if k in pr:
            f = pr[k]
            for kk, vv in r.items():
                pr[kk] = (pr.get(kk, 0) - f * vv) % Q
                if pr[kk] == 0: del pr[kk]
    piv[k] = r
free = [j for j in range(n) if j not in piv]
print("classes", n, "dead", len(deadroots), "relations", len(rows), "nullity", len(free))
assert len(free) == 1, "eigen-space not 1-dimensional"
fj = free[0]
sol = [0] * n; sol[fj] = 1
for k, pr in piv.items(): sol[k] = (-pr.get(fj, 0)) % Q
def ratrec(a):
    a %= Q; r0, r1, s0, s1 = Q, a, 0, 1
    B = int(math.isqrt(Q // 2))
    while r1 > B:
        qq = r0 // r1; r0, r1 = r1, r0 - qq * r1; s0, s1 = s1, s0 - qq * s1
    return (r1, s1) if s1 > 0 else (-r1, -s1)
fr = [ratrec(x) for x in sol]
L = 1
for a, b in fr: L = L * b // math.gcd(L, b)
iv = [a * (L // b) for a, b in fr]
g = 0
for x in iv: g = math.gcd(g, x)
iv = [x // g for x in iv]
if RED:
    iv[(fj + 3) % n] += 1  # break the eigen-symbol
print("integral symbol: max|.|", max(abs(x) for x in iv), "nonzero", sum(1 for x in iv if x))
def phi_ms(i):
    return sum(v * iv[k] for k, v in vec(i).items())
# Hecke check on the integral vector at l = 7, 11, 13 (not imposed)
for l in (7, 11, 13):
    H = heil(l); bad = 0
    for i in range(M):
        c, d = p1rep(i)
        s = sum(phi_ms(p1(c * a + d * cc, c * b + d * dd)) for (a, b, cc, dd) in H)
        if s != AP[l] * phi_ms(i): bad += 1
    print("hecke check l", l, "bad", bad)
def sym(a, m):  # phi({oo -> a/m}) via continued fraction convergents
    pm2, qm2, pm1, qm1 = 0, 1, 1, 0
    x, y = a, m; tot = 0; j = 0
    while True:
        aq, rr = divmod(x, y)
        pj, qj = aq * pm1 + pm2, aq * qm1 + qm2
        c = qj if (j % 2 == 1) else -qj  # det (pj q_{j-1} - p_{j-1} qj) = (-1)^{j-1}
        tot += phi_ms(p1(c, qm1))
        pm2, qm2, pm1, qm1 = pm1, qm1, pj, qj
        j += 1
        if rr == 0: break
        x, y = y, rr
    assert pm1 * m == qm1 * a
    return tot
print("phi{oo->0} =", sym(0, 1), " phi{oo->1/2} =", sym(1, 2))
def ap_count(p):
    s = 0
    for x in range(p):
        v = (4 * x ** 3 + 4 * x * x - 8 * x + 1) % p
        if v: s += 1 if pow(v, (p - 1) // 2, p) == 1 else -1
    return -s
def logp(x, p, P):  # log_p of a p-adic unit x, mod P = p^Mp
    big = P * p ** 6
    y = (pow(x, p - 1, big) - 1) % big
    s = 0; yn = 1
    for nn in range(1, 200):
        yn = yn * y % big
        e = 0; m = nn
        while m % p == 0: m //= p; e += 1
        if nn - e > 40: break
        term = (yn // p ** e) * pow(m, -1, big) % big
        s += term if nn % 2 else -term
    return s * pow(p - 1, -1, big) % big
def cjs(p, k):
    pk = p ** k; Mp = k + 4; P = p ** Mp
    ap = ap_count(p)
    al = 0  # unit root mod P by Hensel from a_p
    al = ap % p
    while True:
        f = (al * al - ap * al + p) % P; df = (2 * al - ap) % P
        nal = (al - f * pow(df, -1, P)) % P
        if nal == al: break
        al = nal
    ai = pow(al, -1, P)
    lg = logp(1 + p, p, P)
    B = (lg // p) * 1  # log(1+p) = p*B
    Binv = pow(B % (P // p), -1, P // p)
    Pd = P // p
    c = [0, 0, 0]
    top = {a: sym(a, pk // p) for a in range(1, pk // p)} if k > 1 else {}
    for a in range(1, pk):
        if a % p == 0: continue
        mu = (pow(ai, k, P) * sym(a, pk) - pow(ai, k + 1, P) * (top.get(a % (pk // p), 0) if k > 1 else sym(0, 1))) % P
        la = logp(a, p, P)
        s = (la // p) * Binv % Pd
        c[0] += mu; c[1] += s * mu; c[2] += (s * (s - 1) // 2 if True else 0) * mu
    md = p ** (k - 1)
    return ap, [x % md for x in c]
cmp = {}
try:
    for line in open('$BSD/k35/out/k35_cmp.tsv'):
        f = line.split('\t')
        if f[0].isdigit(): cmp[int(f[0])] = int(f[4])
except Exception as e:
    print("no cmp", e)
out = []
for p in (5, 7, 11, 13, 17, 19, 23):
    ap, c3 = cjs(p, 4)
    _, c2lv = cjs(p, 2)  # level-p^2 Riemann sum (mod p only, by design)
    q2 = p * p
    theirs = cmp.get(p)
    lam = None
    if theirs is not None and theirs % p:
        lam = (c3[2] % q2) * pow(theirs, -1, q2) % q2
    cands = {'1': 1, '-1': -1, '2': 2, '-2': -2, '1/2': pow(2, -1, q2), '-1/2': -pow(2, -1, q2)}
    fit = [nm for nm, v in cands.items() if lam is not None and (lam - v) % q2 == 0]
    print(f"p {p} a_p {ap} c0,c1,c2 mod p^3 = {c3}  c2 mod p^2 = {c3[2] % q2}  theirs {theirs}  lambda {fit}  levelp2 c2 mod p {c2lv[2] % p}")
    out.append((p, lam))
ap = ap_count(16231)
print("a_p(16231) =", ap, " #E(F_p) =", 16232 - ap, " a_p mod p =", ap % 16231, " p | #E?", (16232 - ap) % 16231 == 0)
print("RESULT", "secs", round(time.time() - t0, 1))
