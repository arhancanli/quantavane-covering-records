# chk_k36_ms.py (17 Dec 2026): first-hand check of the INPUT table sha389_A_table.txt (plus modular symbols of 389a1)
# by PERIOD INTEGRALS of the newform f = sum a_n q^n (a_n from point counts on y^2 + y = x^3 + x^2 - 2x), not Manin symbols.
# For r = u/v (gcd(v, 389) = 1) pick gamma = [a u; 389k v] in Gamma0(389) with gamma(0) = r; since {oo, 0} = 0 (L(E,1) = 0),
# <r> = 2 pi i int_{oo}^{r} f dz = 2 pi i int_{z0}^{gamma z0} f dz = sum a_n/n (e(n gamma z0) - e(n z0)), z0 = (-v + i)/c.
# phi[x] = [g oo] - [g 0] for g = [a' b'; c' d'] in SL2(Z) with c'/d' == x mod 389 (small reps), [r] := Re<r>/Omega^+,
# Omega^+ = pi / AGM(sqrt(e1 - e3), sqrt(e1 - e2)) for (2y+1)^2 = 4x^3 + 4x^2 - 8x + 1 (least positive real period of dx/(2y+1)).
# Usage: python -I chk_k36_ms.py TABLE [red]
import sys, math, resource
import numpy as np
try:
    resource.setrlimit(resource.RLIMIT_AS, (800 << 20, 800 << 20))
except Exception:
    pass
N = 389
tab = open(sys.argv[1]).read().split()
assert tab[0] == '1' and int(tab[1]) == N
phi = [int(v) for v in tab[2:2 + N + 1]]
assert len(phi) == N + 1
if len(sys.argv) > 2 and sys.argv[2] == 'red':
    phi[5] += 1

def egcd(a, b):
    if b == 0:
        return (a, 1, 0)
    g, x, y = egcd(b, a % b)
    return (g, y, x - (a // b) * y)

# small representatives (c', d') of every class x in P^1(Z/389)
reps = {}
for x in range(N + 1):
    if x == N:
        reps[x] = (1, 0); continue
    if x == 0:
        reps[x] = (0, 1); continue
    best = None
    for d in range(1, 40):
        c = (x * d) % N
        if c > N // 2: c -= N
        if math.gcd(c, d) != 1: continue
        m = max(abs(c), d)
        if best is None or m < best[0]: best = (m, c, d)
    reps[x] = (best[1], best[2])
# the cusps needed
def frac(u, v):
    if v == 0: return ('oo',)
    if v < 0: u, v = -u, -v
    g = math.gcd(u, v); return (u // g, v // g)
paths = {}
need = set()
for x, (c, d) in reps.items():
    g, a, b = egcd(c, d)            # a*c + b*d = g = +-1 -> matrix [a' b'; c d] with a' d - b' c = 1
    assert abs(g) == 1
    ap_, bp_ = b * g, -a * g        # ap_*d - bp_*c = g*(b d + a c) = g^2 = 1
    assert ap_ * d - bp_ * c == 1
    r1, r0 = frac(ap_, c), frac(bp_, d)   # g(oo) = a'/c, g(0) = b'/d
    paths[x] = (r1, r0); need.add(r1); need.add(r0)
# a_n
maxc = 0
gam = {}
for r in need:
    if r == ('oo',): continue
    u, v = r
    assert v % N != 0
    if v == 1: k = 1
    else: k = (-pow(N * u % v, -1, v)) % v or v
    c = N * k; a = (1 + u * c) // v
    assert a * v - u * c == 1
    gam[r] = (a, u, c, v); maxc = max(maxc, c)
M = int(8 * maxc) + 10
spf = list(range(M + 1))
for i in range(2, int(M ** 0.5) + 1):
    if spf[i] == i:
        for j in range(i * i, M + 1, i):
            if spf[j] == j: spf[j] = i
def apc(p):
    ys = np.arange(p, dtype=np.int64); h = np.bincount((ys * ys + ys) % p, minlength=p)
    xs = np.arange(p, dtype=np.int64); rhs = (xs * xs % p * xs + xs * xs - 2 * xs) % p
    return p + 1 - (1 + int(h[rhs].sum()))
an = [0] * (M + 1); an[1] = 1
apd = {}
for n in range(2, M + 1):
    p = spf[n]; m = n; e = 0
    while m % p == 0: m //= p; e += 1
    if p not in apd: apd[p] = apc(p)
    if m > 1: an[n] = an[m] * an[n // m]; continue
    if e == 1: an[n] = apd[p]
    elif p == N: an[n] = apd[p] * an[n // p]
    else: an[n] = apd[p] * an[n // p] - p * an[n // (p * p)]
A = np.array(an, dtype=np.float64)
n_all = np.arange(M + 1, dtype=np.float64)
def per(r):
    if r == ('oo',): return 0.0
    a, b, c, d = gam[r]
    K = int(8 * c) + 2
    n = n_all[1:K]; w = A[1:K] / n
    z1 = complex(a, 1.0) / c; z0 = complex(-d, 1.0) / c
    t = w * (np.exp(2j * math.pi * n * z1) - np.exp(2j * math.pi * n * z0))
    return float(t.sum().real)
pv = {r: per(r) for r in need}
rt = sorted(np.roots([4.0, 4.0, -8.0, 1.0]).real, reverse=True)
x0, y0 = math.sqrt(rt[0] - rt[2]), math.sqrt(rt[0] - rt[1])
for _ in range(60): x0, y0 = (x0 + y0) / 2, math.sqrt(x0 * y0)
Om = math.pi / x0
comp = [(pv[paths[x][0]] - pv[paths[x][1]]) / Om for x in range(N + 1)]
nz = [x for x in range(N + 1) if phi[x] != 0]
lam = comp[nz[0]] / phi[nz[0]]
dev = max(abs(comp[x] - lam * phi[x]) for x in range(N + 1))
intdev = max(abs(c - round(c)) for c in comp)
bad = sum(1 for x in range(N + 1) if abs(comp[x] - lam * phi[x]) > 1e-6)
print("a_2 a_3 a_5 a_389 a_16231?", an[2], an[3], an[5], an[N], "terms", M, "max c", maxc, "distinct cusps", len(need))
print("Omega+ (AGM) %.12f  Omega_E = 2 Omega+ = %.12f" % (Om, 2 * Om))
print("lambda (comp/table) %.9f  max|comp - lambda*table| %.2e  max dist of comp to Z %.2e  classes off %d / %d" % (lam, dev, intdev, bad, N + 1))
print("gcd of table", math.gcd(*[abs(v) for v in phi]), "range", min(phi), max(phi))
print("RESULT", "TABLE-OK" if bad == 0 and abs(abs(lam) - 1) < 1e-6 else "TABLE-MISMATCH", "lambda", round(lam, 6))
