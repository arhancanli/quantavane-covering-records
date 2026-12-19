# Program 1b (C-5): step recursion from covering levels -> t(p) <= 2 k(u) + 2, u = log2 p (Theorem R style).
# k(u) <= base + sum_{segments below} (floor(len/d)+1) + floor((u - Y_j)/d_j) + 1, exact rationals / ints.
import sys, json, math
from fractions import Fraction as F
import mpmath as mp
mp.mp.prec = 200
L = [json.loads(l) for l in open(sys.argv[1])]
lev = sorted((int(d['Yceil']), F(d['delta_num'], d['delta_den'])) for d in L)
# envelope: on [Y_j, Y_{j+1}) the drop is max delta over levels with Y_i <= Y_j (valid by monotonicity)
segs = []; best = F(0)
for Y, d in lev:
    best = max(best, d, F(1))
    if segs and segs[-1][0] == Y: segs[-1] = (Y, best)
    else: segs.append((Y, best))
Y0 = segs[0][0]
base = Y0 + 1          # steps starting below Y0: floor(log2 r) drops by >= 1 each step (2^floor(y) in S2)
# A_j = steps from everything below segment j (full segments) + base
A = []; acc = base
for j, (Y, d) in enumerate(segs):
    A.append(acc)
    if j + 1 < len(segs):
        acc += (segs[j+1][0] - Y) // d + 1   # floor(len/d)+1 with exact Fraction floor
def kbound(u):  # u >= Y0, rational/int
    j = max(i for i in range(len(segs)) if segs[i][0] <= u)
    Y, d = segs[j]
    return A[j] + (F(u) - Y) // d + 1
lg = lambda x: mp.log(mp.mpf(x), 2)
# C(w0) = sup over u in [2^w0, Ytop] of (2k(u)+2) log2 u / u ; per segment, k <= A + (u-Y)/d + 1 linear
def Csup(w0):
    lo_u = 2**w0; worst = mp.mpf(0)
    for j, (Y, d) in enumerate(segs):
        hi = segs[j+1][0] if j + 1 < len(segs) else None
        if hi is None or hi <= lo_u: continue
        a = max(Y, lo_u)
        alpha = 2*A[j] + 4 - F(2)*Y/d          # 2k+2 <= alpha + (2/d) u
        bet = F(2)/d
        # (alpha + bet u) log2 u / u = alpha log2u/u + bet log2 u, u in [a, hi]
        t1 = (mp.mpf(alpha.numerator)/alpha.denominator) * (lg(a)/a if alpha >= 0 else lg(hi)/hi)
        t2 = (mp.mpf(bet.numerator)/bet.denominator) * lg(hi)
        worst = max(worst, t1 + t2)
    return worst
def Dc(c):  # max over u in [Y0, Ytop] of 2k(u)+2 - c u ; below Y0: 2*base+2
    c = F(c); worst = F(2*base + 2)
    for j, (Y, d) in enumerate(segs):
        hi = segs[j+1][0] if j + 1 < len(segs) else Y
        for u in (Y, hi):
            v = 2*A[j] + 4 + 2*(F(u) - Y)/d - c*u
            worst = max(worst, v)
    tail_slope = F(2)/segs[-1][1]
    return math.ceil(worst), tail_slope <= c
top = segs[-1][0]
def up4(x):  # round UP to 4 decimals (referee fix F5)
    n = int(mp.ceil(x * 10**4)); return "%d.%04d" % divmod(n, 10**4)
def upsci(D):  # integer D rounded UP to 7 significant digits (referee fix F5)
    e = len(str(D)) - 1; m = -(-D // 10**(e - 6))
    if m >= 10**7: m //= 10; e += 1
    return "%d.%06de+%d" % (m // 10**6, m % 10**6, e)
print("levels", len(segs), "Y0", Y0, "log2 Ytop", float(lg(top)), "last drop", float(segs[-1][1]))
for w0 in [16, 20, 24, 32, 64, 128, 256, 1024, 2048, 3000]:
    if 2**w0 < top: print("C(w0=%d) = %s" % (w0, up4(Csup(w0))))
for c in ["0.15", "0.1435", "0.10", "0.0934", "0.05", "0.01", "0.001"]:
    D, ok = Dc(c); print("c=%s D=%s tail_ok=%s" % (c, D if D < 10**12 else upsci(D), ok))
print("RESULT c5_rec done")
