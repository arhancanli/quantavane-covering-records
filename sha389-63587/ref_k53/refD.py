# refD.py (REFEREE K-53): own division-sequence ladder (8-term window, Shipsey/Stange doubling) for psi_n(P) on 389a1,
# h(P) = q_p(-psi_{m-1} psi_{m+1})/(2 m^2) mod p, m = #E(F_p), D(p) = h1 h2 - <P1,P2>^2 (pairing by polarisation).
import sys, cypari2
gp = cypari2.Pari(); gp.allocatemem(10**9)
E = gp('ellinit([0,1,1,-2,0])'); a1, a2, a3, a4, a6 = 0, 1, 1, -2, 0
b2, b4, b6 = a1*a1 + 4*a2, 2*a4 + a1*a3, a3*a3 + 4*a6
b8 = a1*a1*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3*a3 - a4*a4
PTS = {'P1': (-1, 1), 'P2': (0, 0), 'P12': (1, 0)}
def init(x, y):
    p2 = 2*y + a1*x + a3
    p3 = 3*x**4 + b2*x**3 + 3*b4*x**2 + 3*b6*x + b8
    p4 = p2*(2*x**6 + b2*x**5 + 5*b4*x**4 + 10*b6*x**3 + 10*b8*x**2 + (b2*b8 - b4*b6)*x + (b4*b8 - b6*b6))
    p5 = p4*p2**3 - p3**3
    return [-p2, -1, 0, 1, p2, p3, p4, p5], p2          # psi_{-2..5}: window for k = 1 is psi_{k-3..k+4}
def psi_pair(x, y, n, mod=None):
    """returns (psi_{n-1}, psi_n, psi_{n+1}) for n >= 2, exact if mod is None"""
    W, p2 = init(x, y); i2 = pow(p2, -1, mod) if mod else None
    R = (lambda v: v % mod) if mod else (lambda v: v)
    W = [R(v) for v in W]
    for bit in bin(n)[3:]:
        g = lambda j: W[j + 3]                           # psi_{k+j}, j = -3..4
        o = lambda j, k2: (g(j+2)*g(j)**3 - g(j-1)*g(j+1)**3)                      # psi_{2(k+j)+1}
        e = lambda j: (g(j)*(g(j+2)*g(j-1)**2 - g(j-2)*g(j+1)**2))                 # psi_{2(k+j)} * psi_2
        dv = (lambda v: R(v*i2)) if mod else (lambda v: v // p2)
        V = [o(-2,0), dv(e(-1)), o(-1,0), dv(e(0)), o(0,0), dv(e(1)), o(1,0), dv(e(2)), o(2,0)]  # psi_{2k-3..2k+5}
        V = [R(v) for v in V]
        W = V[0:8] if bit == '0' else V[1:9]
    return W[2], W[3], W[4]
def selftest():
    for nm, (x, y) in PTS.items():
        for n in range(2, 41):
            pm, pn, pp = psi_pair(x, y, n)
            Q = gp.ellmul(E, gp([x, y]), n); xq = gp(Q[0])
            assert gp(f'{xq} == (({x})*({pn})^2 - ({pm})*({pp}))/({pn})^2') and gp(f'denominator({xq}) == ({pn})^2'), (nm, n)
    return "selftest psi_n n<=40 exact (x(nP) and denominator = psi_n^2) OK"
def D(p):
    ap = int(gp.ellap(E, p)); m = p + 1 - ap; M2 = p*p; h = {}
    for nm, (x, y) in PTS.items():
        pm, pn, pp = psi_pair(x, y, m, M2)
        assert pn % p == 0, (p, nm)                       # mP in E_1
        u = (-pm*pp) % M2; assert u % p
        q = ((pow(u, p-1, M2) - 1) // p) % p
        h[nm] = q * pow(2*m*m, -1, p) % p
    pr = (h['P12'] - h['P1'] - h['P2']) * pow(2, -1, p) % p
    return (h['P1']*h['P2'] - pr*pr) % p, ap
if __name__ == '__main__':
    print(selftest())
    if sys.argv[1] == 'pari':          # compare with PARI ellpadicregulator: Reg_p / p^2 == c * D (mod p), c constant?
        rat = set(); n = 0
        for p in [int(t) for t in gp('primes([5, 700])')]:
            if p in (389,): continue
            d, ap = D(p)
            if ap % p == 0 or d == 0: continue
            R = gp(f'ellpadicregulator(ellinit([0,1,1,-2,0]), {p}, 6, [[-1,1],[0,0]])')
            v = gp(f'valuation({R}, {p})'); r = gp(f'truncate(({R})/{p}^2) % {p}') if int(v) >= 2 else None
            rat.add(int(gp(f'Mod({r},{p})/Mod({d},{p}) == Mod(4,{p})')) if r is not None else ('v', int(v))); n += 1
        print(f"RESULT refD-vs-PARI primes={n} (Reg_p/p^2 == 4 D mod p) outcomes={rat}")
    elif sys.argv[1] == 'scan':
        lo, hi = int(sys.argv[2]), int(sys.argv[3]); z = []; cnt = 0
        for p in [int(t) for t in gp(f'primes([{lo}, {hi}])')]:
            if p < 7 or p == 389: continue
            ap = int(gp.ellap(E, p))
            if ap % p == 0 or ap == 1: continue
            d, _ = D(p); cnt += 1
            if d == 0: z.append(p)
        print(f"RESULT refD-scan [{lo},{hi}] ordinary_nonanomalous={cnt} D_zeros={z}")
    else:
        for p in map(int, sys.argv[1:]):
            d, ap = D(p); print(f"REFD p={p} a_p={ap} D={d}")
