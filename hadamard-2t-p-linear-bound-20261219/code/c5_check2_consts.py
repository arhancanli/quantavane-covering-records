# Program 2b (C-5): independent sampling check that no u violates program 1's C(w0) and D_c values.
# Uses its own top-down step bound (same as c5_check2.bound, re-implemented) evaluated at segment starts, at the first
# 50 jump points of every segment, and at 20,000 log-uniform random u. Any sample above a reported value = FAIL.
import sys, json, re, random
from fractions import Fraction as F
import mpmath as mp
mp.mp.prec = 200
cert = [json.loads(l) for l in open(sys.argv[1])]; rep = open(sys.argv[2]).read()
Cs = {int(a): mp.mpf(b) for a, b in re.findall(r"C\(w0=(\d+)\) = ([\d.]+)", rep)}
Ds = {F(a): int(float(b)) for a, b in re.findall(r"c=([\d.]+) D=([\d.e+]+)", rep)}
lev = sorted((int(d['Yceil']), F(d['delta_num'], d['delta_den'])) for d in cert)
env = []; m = F(1)
for Y, dl in lev:
    m = max(m, dl)
    if env and env[-1][0] == Y: env[-1] = (Y, m)
    else: env.append((Y, m))
starts = [Y for Y, _ in env]
import bisect
def bound(u):
    j = bisect.bisect_right(starts, u) - 1
    steps = 0; top = F(u)
    for Y, dl in reversed(env[:j+1]):
        steps += (top - Y) // dl + 1; top = F(Y)
    return steps + env[0][0] + 1
# cumulative to make it fast: precompute full-segment counts
full = [0]
for i in range(len(env)-1): full.append(full[-1] + (env[i+1][0]-env[i][0]) // env[i][1] + 1)
def bound_fast(u):
    j = bisect.bisect_right(starts, u) - 1
    return full[j] + (F(u) - env[j][0]) // env[j][1] + 1 + env[0][0] + 1
assert all(bound(u) == bound_fast(u) for u in [starts[5], starts[100] + 7, starts[-1] + 10**6])
samples = set()
for j, (Y, dl) in enumerate(env):
    for mm in range(50): samples.add(Y + mm*dl)  # jump points (exact rationals)
random.seed(7)
top = starts[-1]
for _ in range(20000):
    e = random.uniform(4.6, float(mp.log(top, 2)))
    samples.add(int(mp.mpf(2)**e))
viol = 0; n = 0
for u in samples:
    if u <= starts[0] or u > top: continue
    t = 2*bound_fast(u) + 2; n += 1
    lu = mp.log(mp.mpf(u.numerator)/u.denominator if isinstance(u, F) else mp.mpf(u), 2)
    r = mp.mpf(t) * lu / (mp.mpf(u.numerator)/u.denominator if isinstance(u, F) else mp.mpf(u))
    for w0, C in Cs.items():
        if lu >= w0 and r > C + mp.mpf('1e-4'): viol += 1
    for c, D in Ds.items():
        uu = F(u); 
        if t > c*uu + D + 1: viol += 1
print("samples", n, "C entries", len(Cs), "D entries", len(Ds), "violations", viol)
print("RESULT c5_check2_consts", "OK" if viol == 0 else "FAIL")
