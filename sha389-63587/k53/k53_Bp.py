"""k53_Bp.py (K-53 program B', independent of program A's code): Python, memoised recursive EDS mod p^2 (no 8-term ladder),
multiplier m' = exact order of P_i in E(F_p) (PARI ellorder; A uses m = #E(F_p) for all three points), heights
h(P) = q_p(-psi_{m'-1} psi_{m'+1}) / (2 m'^2) mod p (Lemma FQ; scaling-invariant), D = h1 h2 - ((h3 - h1 - h2)/2)^2 mod p.
Usage: python -I k53_Bp.py p [p ...]   -> one line per prime with D_B' and D_A."""
import sys, subprocess
from functools import lru_cache
import cypari2
pari = cypari2.Pari()
E = pari('ellinit([0,1,1,-2,0])')
PTS = [(-1, 1), (0, 0), (1, 0)]
def heights(p):
    M = p * p; Ep = pari.ellinit([0, 1, 1, -2, 0], p); out = []
    for (x, y) in PTS:
        mp = int(pari.ellorder(Ep, [x, y]))
        w2 = 2 * y + 1; w3 = 3*x**4 + 4*x**3 - 12*x**2 + 3*x - 3
        w4 = w2 * (2*x**6 + 4*x**5 - 20*x**4 + 10*x**3 - 30*x**2 - 8*x + 11)
        i2 = pow(w2, -1, M)
        @lru_cache(maxsize=None)
        def W(n):
            if n < 0: return (-W(-n)) % M
            if n <= 4: return (0, 1, w2, w3, w4)[n] % M
            k = n // 2
            if n % 2: return (W(k+2) * W(k)**3 - W(k-1) * W(k+1)**3) % M
            return W(k) * (W(k+2) * W(k-1)**2 - W(k-2) * W(k+1)**2) * i2 % M
        assert W(mp) % p == 0
        phi = (-W(mp - 1) * W(mp + 1)) % M
        q = ((pow(phi, p - 1, M) - 1) // p) % p
        out.append(q * pow(2 * mp * mp, -1, p) % p)
    h1, h2, h3 = out; H12 = (h3 - h1 - h2) * pow(2, -1, p) % p
    return (h1 * h2 - H12 * H12) % p
for p in map(int, sys.argv[1:]):
    ap = int(pari.ellap(E, p))
    A = subprocess.run(['bin/k53_eds'], input=f'{p} {ap}\n', capture_output=True, text=True).stdout.split()
    print(f"Bp p={p} a_p={ap} D_Bp={heights(p)} D_A={A[6]}")
