"""k53_B.py (K-53 program B): PARI ellpadicregulator (Mazur-Stein-Tate, PARI's own code) vs program A's D(p).
Usage: python -I k53_B.py A_output_file [maxcount] -> prints ratio statistics; ratio = (Reg_p/p^2 mod p) / D(p) must be constant."""
import sys, collections, cypari2
pari = cypari2.Pari(); pari.allocatemem(256 * 10**6)
E = pari('ellinit([0,1,1,-2,0])'); S = pari('[[-1,1],[0,0]]')
rows = [l.split() for l in open(sys.argv[1]) if len(l.split()) >= 14 and l.split()[2] == 'O']
mx = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
cnt = collections.Counter(); zeroagree = 0; bad = []
for r in rows[:mx]:
    p = int(r[0]); D = int(r[6])
    R = pari.ellpadicregulator(E, p, 4, S)
    v = int(pari.valuation(R, p)); u = int(pari.lift(pari.Mod(R / p**2, p))) if v >= 2 else None
    if D == 0 or u in (None, 0):
        zeroagree += (D == 0) == (u in (None, 0) or v > 2); bad += [] if (D == 0) == (u in (None, 0) or v > 2) else [p]; continue
    cnt[u * pow(D, -1, p) % p if True else 0] += 0
    rat = u * pow(D, -1, p) % p
    cnt['4' if rat == 4 % p else ('-4' if rat == (-4) % p else 'other')] += 1
    if rat not in (4 % p, (-4) % p): bad.append(p)
print(f"RESULT K53-B primes={sum(v for k, v in cnt.items() if k in ('4','-4','other'))} ratio={dict((k, v) for k, v in cnt.items() if k in ('4','-4','other'))} zero_cases_agree={zeroagree} bad={bad[:10]}")
