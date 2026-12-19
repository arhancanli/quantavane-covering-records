# REFEREE K-57 (fresh referee, 19 Dec 2026): own recomputation of D(p) for 389a1.
# Independent of k53_eds.c and k57_jac.c: Python big integers, memoised EDS recursion, initial division values from the
# b-invariant formulas (checked against exact denominators of nP), a_p from PARI ellap, AND a second pairing route:
# <P1,P2> by the parallelogram law with P4 = P1 - P2 = (4,8), i.e. H12' = (h(P1+P2) - h(P1-P2))/4 (other points than the lane's).
# Also: PARI ellpadicregulator (an E2-based algorithm, not Lemma FQ) against 4D at several primes; basis/saturation check.
import sys, random, time, cypari2
pari = cypari2.Pari(); pari.allocatemem(350 * 10**6, silent=True)
a1, a2, a3, a4, a6 = 0, 1, 1, -2, 0
E = pari.ellinit([a1, a2, a3, a4, a6])
b2 = a1*a1 + 4*a2; b4 = 2*a4 + a1*a3; b6 = a3*a3 + 4*a6
b8 = a1*a1*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3*a3 - a4*a4
def init_w(x, y):
    w2 = 2*y + a1*x + a3
    w3 = 3*x**4 + b2*x**3 + 3*b4*x**2 + 3*b6*x + b8
    w4 = w2 * (2*x**6 + b2*x**5 + 5*b4*x**4 + 10*b6*x**3 + 10*b8*x**2 + (b2*b8 - b4*b6)*x + (b4*b8 - b6*b6))
    return w2, w3, w4
PTS = {'P1': (-1, 1), 'P2': (0, 0), 'P3': (1, 0), 'P4': (4, 8)}
out = []
def log(s): print(s); out.append(s)

# --- 0. points, basis, canonical division values = exact denominators
for k, (x, y) in PTS.items(): assert y*y + a1*x*y + a3*y == x**3 + a2*x*x + a4*x + a6, k
assert [int(c) for c in pari.elladd(E, [-1, 1], [0, 0])] == [1, 0]
assert [int(c) for c in pari.ellsub(E, [-1, 1], [0, 0])] == [4, 8]
H = pari.ellheightmatrix(E, [[-1, 1], [0, 0]]); det = pari.matdet(H)
log('BASIS det(ellheightmatrix[P1,P2]) = %s (LMFDB 389.a1 regulator 0.152460177943144)' % str(det)[:22])
def W_exact(x, y, N):
    w2, w3, w4 = init_w(x, y); W = {0: 0, 1: 1, 2: w2, 3: w3, 4: w4}
    def g(n):
        if n in W: return W[n]
        k = n // 2
        if n % 2: r = g(k+2)*g(k)**3 - g(k-1)*g(k+1)**3
        else:
            num = (g(k+2)*g(k-1)**2 - g(k-2)*g(k+1)**2) * g(k); assert num % w2 == 0; r = num // w2
        W[n] = r; return r
    return [g(n) for n in range(1, N+1)]
bad = 0
for k, (x, y) in PTS.items():
    Ws = W_exact(x, y, 24)
    for n in range(2, 25):
        Q = pari.ellmul(E, [x, y], n)
        if len(Q) == 1: bad += 1; continue
        if int(pari.denominator(Q[0])) != Ws[n-1]**2: bad += 1
log('CANON psi_n(P)^2 == denominator(x(nP)) for n=2..24, P in P1..P4: mismatches=%d' % bad)

# --- 1. own D(p) via memoised EDS mod p^2
def Wmod(x, y, mod, idx):
    w2, w3, w4 = init_w(x, y); iw2 = pow(w2 % mod, -1, mod)
    W = {0: 0, 1: 1, 2: w2 % mod, 3: w3 % mod, 4: w4 % mod}
    sys.setrecursionlimit(10000)
    def g(n):
        if n in W: return W[n]
        k = n // 2
        if n % 2: r = (g(k+2)*g(k)**3 - g(k-1)*g(k+1)**3) % mod
        else: r = (g(k+2)*g(k-1)**2 - g(k-2)*g(k+1)**2) * g(k) * iw2 % mod
        W[n] = r; return r
    return [g(n) for n in idx]
def h_of(pt, p, m):
    x, y = PTS[pt]; M = p*p
    wm1, wm, wp1 = Wmod(x, y, M, [m-1, m, m+1])
    assert wm % p == 0, ('psi_m not 0 mod p', pt, p)
    N = (-wm1 * wp1) % M
    q = ((pow(N, p-1, M) - 1) % M) // p
    return q * pow(2*m*m % p, -1, p) % p
def D_of(p, mult=1):
    ap = int(pari.ellap(E, p)); m = (p + 1 - ap) * mult
    if ap % p == 0 or (ap - 1) % p == 0: return ap, None
    h = {k: h_of(k, p, m) for k in PTS}
    i2 = pow(2, -1, p); i4 = pow(4, -1, p)
    H12 = (h['P3'] - h['P1'] - h['P2']) * i2 % p
    H12b = (h['P3'] - h['P4']) * i4 % p
    D = (h['P1']*h['P2'] - H12*H12) % p; Db = (h['P1']*h['P2'] - H12b*H12b) % p
    return ap, (h['P1'], h['P2'], h['P3'], h['P4'], D, Db)

# --- 2. PARI ellpadicregulator (E2 / Monsky-Washnitzer based) against 4 D
for p in [1009, 5003, 10007, 16223, 16231, 30011, 60013]:
    t = time.time(); ap, r = D_of(p)
    try:
        R = pari.ellpadicregulator(E, p, 4, [[-1, 1], [0, 0]]); v = int(pari.valuation(R, p))
        dig = int(pari.lift(R / p**2 + pari('O(%d)' % p))) if v >= 2 else None
        log('PADICREG p=%d v_p(Reg)=%d Reg/p^2 mod p=%s 4D=%d D_parallelogram_eq=%s secs=%.1f' % (p, v, dig, 4*r[4] % p, r[4] == r[5], time.time()-t))
    except Exception as e: log('PADICREG p=%d ERROR %s' % (p, str(e)[:80]))
R3 = pari.ellpadicregulator(E, 16231, 6, [[-1, 1], [1, 0]]); log('PADICREG basis [P1,P3] p=16231 prec 6: v_p=%s Reg=%s' % (pari.valuation(R3, 16231), str(R3)[:60]))

# --- 3. 200 random primes in (102620000, 200000000] + named primes
rng = random.Random(20261219); S = set()
while len(S) < 200: S.add(int(pari.nextprime(rng.randrange(102620001, 199999000))))
named = [16223, 16231, 32667367]
rows = []; zeros = []; mism_par = 0; mism_mult = 0; nadm = 0
for i, p in enumerate(sorted(S) + named):
    ap, r = D_of(p)
    if r is None: rows.append('%d %d X' % (p, ap)); continue
    nadm += 1
    if r[4] != r[5]: mism_par += 1
    if r[4] == 0: zeros.append(p)
    if i % 10 == 0 or p in named:
        _, r2 = D_of(p, 3)
        if r2[4] != r[4]: mism_mult += 1
    rows.append('%d %d O %d %d %d %d' % (p, ap, r[0], r[1], r[2], r[4]))
open(sys.argv[1], 'w').write('\n'.join(rows) + '\n')
log('RESULT REF-K57 own-D primes=%d admissible=%d zeros=%s parallelogram_mismatch=%d multiple3m_mismatch=%d' % (len(S)+3, nadm, zeros, mism_par, mism_mult))
lo, hi = int(pari.primepi(102600000)), int(pari.primepi(200000000))
log('COUNT primepi(2e8)-primepi(102600000) = %d (claim 5,176,287)' % (hi - lo))
