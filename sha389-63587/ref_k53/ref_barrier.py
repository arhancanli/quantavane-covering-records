# ref_barrier.py (REFEREE K-46/K-47): own BKLPR barrier masses m(P) and zeta(10)/zeta(5); direct sum over n (not the K-46 forms).
from mpmath import mp, mpf, zeta, nprod, inf
mp.dps = 30
def PR(p, n):
    c = 1 / nprod(lambda j: 1 + mpf(p)**(-j), [0, inf]); r = c
    for j in range(1, n + 1): r *= mpf(p) / (mpf(p)**j - 1)
    return r
def tails(p):
    ev = 1 - 2 * PR(p, 0); od = 1 - 2 * PR(p, 1)          # P(s >= 2 | even), P(s >= 3 | odd)
    return ev, od
for P in [(5,), (3,), (3, 5), (2, 3, 5), (2, 3, 5, 7), (7,), (97,)]:
    e = o = mpf(1)
    for p in P: a, b = tails(p); e *= a; o *= b
    m = (e + o) / 2
    print(f"P={P} m={mp.nstr(m, 10)} cap={mp.nstr(1 - m, 10)}")
print("zeta10/zeta5 =", mp.nstr(zeta(10) / zeta(5), 15), " P(d>=2) =", mp.nstr(1 - zeta(10) / zeta(5), 6))
