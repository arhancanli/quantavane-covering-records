# K-57: second p-adic digit at the regulator-Wieferich prime p = 16231 (PARI ellpadicregulator, one program).
import cypari2, sys, time
P = cypari2.Pari(); P.allocatemem(380 * 10**6, silent=True); P.default("parisizemax", 380 * 10**6)
E = P.ellinit([0, 1, 1, -2, 0]); p = int(sys.argv[1]); n = int(sys.argv[2])
t = time.time()
R = P.ellpadicregulator(E, p, n, [[-1, 1], [0, 0]])
v = P.valuation(R, p)
print('RESULT k57reg p=%d n=%d Reg_p=%s valuation=%s secs=%.1f' % (p, n, str(R)[:120], v, time.time() - t))
for q in (16223, 3001):
    if p == 16231:
        R2 = P.ellpadicregulator(E, q, 3, [[-1, 1], [0, 0]]); print('CONTROL p=%d valuation=%s' % (q, P.valuation(R2, q)))
