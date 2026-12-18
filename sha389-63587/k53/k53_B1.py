"""k53_B1.py (K-53 program B at single primes): Reg_p via PARI ellpadicregulator(E, p, n, [P1,P2]); prints v_p(Reg_p) and
u = Reg_p/p^2 mod p, and 4*D(p) from program A for comparison. Usage: python -I k53_B1.py p [p ...]"""
import sys, time, subprocess, cypari2
pari = cypari2.Pari(); pari.allocatemem(512 * 10**6)
E = pari('ellinit([0,1,1,-2,0])'); S = pari('[[-1,1],[0,0]]')
for p in map(int, sys.argv[1:]):
    t = time.time(); ap = int(pari.ellap(E, p))
    A = subprocess.run(['bin/k53_eds'], input=f'{p} {ap}\n', capture_output=True, text=True).stdout.split()
    R = pari.ellpadicregulator(E, p, 4, S); v = int(pari.valuation(R, p))
    u = int(pari.lift(pari.Mod(R / p**2, p))) if v == 2 else None
    w = int(pari.lift(pari.Mod(R / p**3, p))) if v >= 3 else None
    print(f"B1 p={p} a_p={ap} D_A={A[6]} 4D_A={4*int(A[6]) % p} v_p(Reg_p)={v} Reg/p^2 mod p={u} Reg/p^3 mod p={w} secs={time.time()-t:.1f}", flush=True)
