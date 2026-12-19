# K-57: the 10 primes in (102.6e6, 2e8] where Program 2 declined (tiny order of P_i mod p): decide D(p) by Program 1 (k53_eds)
# and Program B (k56_lib.heights_B, memoised psi recursion), a_p from PARI ellap.
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'k56'))
import k56_lib as L
pari, E = L.pari_setup()
ps = [int(x) for x in open('out/flagged_primes.txt')]
pairs = [(p, int(pari.ellap(E, p))) for p in ps]
A = L.run_A(pairs)
agree = 0; zeros = []; rows = []
for p, a in pairs:
    B = L.heights_B(p, a)
    ra = A.get(p)
    rows.append((p, a, ra, B))
    if ra and ra[0] == 'O' and B is not None and tuple(ra[1:]) == tuple(B): agree += 1
    if (ra and ra[0] == 'O' and ra[4] == 0) or (B is not None and B[3] == 0): zeros.append(p)
for r in rows: print('ROW', r)
print('RESULT k57flagged n=%d A_eq_B=%d Dzeros=%s' % (len(ps), agree, zeros))
