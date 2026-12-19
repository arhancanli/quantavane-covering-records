# k56_lib.py (D1 BSD K-56, 19 Dec 2026). Shared helpers: prime sieve, a_p (PARI), Program A (k53_eds binary, K-53),
# Program B (fresh Python EDS for Lemma FQ heights, written here from the division-polynomial recursions),
# rational reconstruction T-A (Wang, Python) and T-B (PARI bestappr).
import os, subprocess, math
BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'k53', 'bin', 'k53_eds')
AI = [0, 1, 1, -2, 0]                      # 389a1: y^2 + y = x^3 + x^2 - 2x
PTS = [(-1, 1), (0, 0), (1, 0)]            # P1, P2, P3 = P1 + P2

def small_primes(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b'\x00\x00'
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(n + 1) if s[i]]

def primes_range(lo, hi, base=None):       # primes in [lo, hi)
    if base is None: base = small_primes(int(hi ** .5) + 2)
    seg = bytearray([1]) * (hi - lo)
    for q in base:
        if q * q >= hi: break
        st = max(q * q, (lo + q - 1) // q * q)
        seg[st - lo::q] = bytearray(len(range(st - lo, hi - lo, q)))
    return [lo + i for i in range(hi - lo) if seg[i] and lo + i >= 2]

def pari_setup():
    import cypari2
    pari = cypari2.Pari(); pari.allocatemem(200 * 10**6, silent=True) if hasattr(pari, 'allocatemem') else None
    return pari, pari.ellinit(AI)

def run_A(pairs):
    """Program A (k53_eds, K-53). pairs = [(p, a_p)]. Returns {p: (kind, h1, h2, h3, D)} for kind O; S/A kinds recorded."""
    inp = ''.join('%d %d\n' % pa for pa in pairs).encode()
    out = subprocess.run([BIN], input=inp, capture_output=True, check=True).stdout.decode().split('\n')
    res = {}
    for ln in out:
        f = ln.split()
        if len(f) < 3: continue
        p = int(f[0])
        if f[2] == 'O' and len(f) >= 7 and f[3] != 'ERR':
            res[p] = ('O', int(f[3]), int(f[4]), int(f[5]), int(f[6]))
        else:
            res[p] = (f[2], None, None, None, None)
    return res

# ---------------- Program B: fresh Python EDS (division polynomials of a point) ----------------
a1, a2, a3, a4, a6 = AI
b2 = a1 * a1 + 4 * a2; b4 = 2 * a4 + a1 * a3; b6 = a3 * a3 + 4 * a6
b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4

def psi_base(x, y):
    p2 = 2 * y + a1 * x + a3
    p3 = 3 * x**4 + b2 * x**3 + 3 * b4 * x**2 + 3 * b6 * x + b8
    p4 = p2 * (2 * x**6 + b2 * x**5 + 5 * b4 * x**4 + 10 * b6 * x**3 + 10 * b8 * x**2 + (b2 * b8 - b4 * b6) * x + (b4 * b8 - b6 * b6))
    return p2, p3, p4

def psi_mod(x, y, ns, mod, b8shift=0):
    p2, p3, p4 = psi_base(x, y)
    if b8shift: p3 += b8shift                 # RED switch: corrupt psi_3
    i2 = pow(p2 % mod, -1, mod)
    memo = {0: 0, 1: 1, 2: p2 % mod, 3: p3 % mod, 4: p4 % mod}
    def W(n):
        if n in memo: return memo[n]
        if n < 0: return (-W(-n)) % mod
        k = n // 2
        if n % 2:   # n = 2k+1, k >= 2
            v = (W(k + 2) * pow(W(k), 3, mod) - W(k - 1) * pow(W(k + 1), 3, mod)) % mod
        else:       # n = 2k, k >= 3
            v = W(k) * (W(k + 2) * W(k - 1) ** 2 - W(k - 2) * W(k + 1) ** 2) % mod * i2 % mod
        memo[n] = v; return v
    import sys; sys.setrecursionlimit(10000)
    return [W(n) for n in ns]

def heights_B(p, ap, b8shift=0):
    m = p + 1 - ap; p2 = p * p; hs = []
    for (x, y) in PTS:
        lo, mid, hi = psi_mod(x, y, [m - 1, m, m + 1], p2, b8shift)
        if mid % p: return None                     # m P not in E^1: impossible for a correct program
        N = (-lo * hi) % p2
        if N % p == 0: return None
        q = ((pow(N, p - 1, p2) - 1) // p) % p
        hs.append(q * pow(2 * m * m % p, -1, p) % p)
    h1, h2, h3 = hs
    H12 = (h3 - h1 - h2) * pow(2, -1, p) % p
    return h1, h2, h3, (h1 * h2 - H12 * H12) % p

def qp(n, p):
    return ((pow(n, p - 1, p * p) - 1) // p) % p

# ---------------- rational reconstruction ----------------
def wang(X, M, B):
    """T-A. Unique u/v (|u| <= B, 0 < v <= B, gcd 1) with u == v X mod M when 2 B^2 < M; else None."""
    r0, r1, t0, t1 = M, X % M, 0, 1
    while r1 > B:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if t1 == 0 or abs(t1) > B or math.gcd(r1, abs(t1)) != 1: return None
    if t1 < 0: r1, t1 = -r1, -t1
    return (r1, t1)

def crt(res):
    X, M = 0, 1
    for (p, v) in res:
        X = X + M * ((v - X) * pow(M, -1, p) % p); M *= p
    return X, M
