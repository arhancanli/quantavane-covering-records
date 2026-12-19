# Program 2 (C-5), independent of c5_cov/c5_rec: (a) interval re-verification of every certificate line (mpmath.iv),
# (b) brute circular-gap check of the covering lemma at small levels, (c) exact greedy on random integers vs the
# step bound recomputed here by a top-down segment walk (own code), (d) reds.  usage: cert.jsonl [red]
import sys, json, random, math
from fractions import Fraction as F
from mpmath import iv, mp
cert = [json.loads(l) for l in open(sys.argv[1])]
RED = len(sys.argv) > 2 and sys.argv[2] == 'red'
if RED:   # tamper: one det-breaking row, one Yceil too small, one delta too big, one gap bound /4 claim
    cert[5]['rows'][0][0] = str(int(cert[5]['rows'][0][0]) + 1)
    cert[40]['Yceil'] = str(int(cert[40]['Yceil']) // 2)
    cert[80]['delta_num'] += 2**20
bmax = max(d['beta'] for d in cert)
iv.prec = int(3*bmax) + 300
TH = iv.log(10)/iv.log(2); PH = iv.log(26)/iv.log(2)
bad = 0
def mpf2F(x):
    man, ex = mp.mpf(x).man_exp
    return F(man) * (F(2)**ex)
for d in cert:
    R = [[int(x) for x in r] for r in d['rows']]
    (a1,a2,a3),(b1,b2,b3),(c1,c2,c3) = R
    if abs(a1*(b2*c3-b3*c2) - a2*(b1*c3-b3*c1) + a3*(b1*c2-b2*c1)) != 1: bad += 1; continue
    Bt = sum(abs(r[0]) for r in R); Ct = sum(abs(r[1]) for r in R)
    Et = sum(abs(r[0]*TH + r[1]*PH + r[2]) for r in R)
    Yup = (Bt*TH + Ct*PH).b
    dlo = (-iv.log(1 - iv.mpf(2)**(-Et))/iv.log(2)).a
    if not (Yup <= int(d['Yceil'])): bad += 1; continue
    if not (F(d['delta_num'], d['delta_den']) <= mpf2F(dlo)): bad += 1; continue
print("(a) interval re-verification: lines", len(cert), "bad", bad)
# (b) brute gaps: every circular gap of {frac(b th + c ph): 0<=b<=Bt, 0<=c<=Ct} must be <= Et (claimed in lemma)
mp.prec = 120; th = mp.log(10)/mp.log(2); ph = mp.log(26)/mp.log(2)
gb = 0; nb = 0
for d in cert:
    R = [[int(x) for x in r] for r in d['rows']]
    Bt = sum(abs(r[0]) for r in R); Ct = sum(abs(r[1]) for r in R)
    if (Bt+1)*(Ct+1) > 4*10**5: continue
    Et = float(sum(abs(r[0]*th + r[1]*ph + r[2]) for r in R))
    if RED: Et /= 4
    pts = sorted(float((b*th + c*ph) % 1) for b in range(Bt+1) for c in range(Ct+1))
    g = max(max(pts[i+1]-pts[i] for i in range(len(pts)-1)), 1 - pts[-1] + pts[0])
    nb += 1
    if g > Et + 1e-12: gb += 1
print("(b) brute gap levels", nb, "violations", gb)
# (c) own step bound: top-down walk over segments, then exact greedy on random L
lev = sorted((int(d['Yceil']), F(d['delta_num'], d['delta_den'])) for d in cert)
env = []; m = F(1)
for Y, dl in lev:
    m = max(m, dl); env.append((Y, m))
def bound(u):
    steps = 0; top = F(u)
    for Y, dl in reversed(env):
        if Y > top: continue
        n = (top - Y) // dl + 1
        steps += n; top = F(Y)
    return steps + env[0][0] + 1
def greedy(L):
    r = L; k = 0
    while r:
        y = r.bit_length(); best = 0; v10 = 1; b = 0
        while v10 <= r:
            v = v10
            while v <= r:
                s = v << ((r // v).bit_length() - 1)
                if s > best: best = s
                v *= 26
            v10 *= 10
        r -= best; k += 1
    return k
random.seed(20261219); viol = 0; worst = 0
for trial in range(60):
    bits = random.choice([40, 80, 160, 320, 480])
    L = random.getrandbits(bits) | (1 << (bits-1))
    k = greedy(L); kb = bound(math.log2(L) if bits < 1000 else bits)
    worst = max(worst, k / kb)
    if k > kb: viol += 1
print("(c) greedy trials 60 violations", viol, "max k/bound %.3f" % worst)
ok = bad == 0 and gb == 0 and viol == 0
print("RESULT c5_check2", "OK" if ok else "FAIL", "red" if RED else "")
sys.exit((0 if not ok else 3) if RED else (0 if ok else 1))
