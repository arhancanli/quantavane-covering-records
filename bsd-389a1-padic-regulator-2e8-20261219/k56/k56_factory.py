# k56_factory.py (D1 BSD K-56, 19 Dec 2026). Factory D1-K56: GENERATE hypotheses "X(p) == F(key(p)) mod p for all
# ordinary non-anomalous p" (X from the Lemma FQ heights of 389a1, key = Frobenius data), KILL each cell exactly by
# rational reconstruction (T-A Wang, T-B PARI bestappr must agree) + 2 held-out primes; plus the regulator-Wieferich
# census (D(p) = 0) to XMAX. Grammar:
#   F0: key a_p, |a| <= 200;   X in {D, h1, H12} x T in {1, 1/q_p(2), 1/q_p(3), 1/q_p(5)}   (12 combos)
#   F1: key (a_p, p mod N), N = 3..48, |a| <= 30, X = D
#   F2: key (a_p, (n/p)), n in NL, |a| <= 30, X = D
#   RED: planted X = (a^3 - 7a + 11)/(a^2 + 5) in F0 shape: a cell is RED-FAIL if killed while H(F(a)) < B.
# Each cell keeps its LAST CAP (p, value) pairs (largest primes); reconstruction from CAP-2, check 2 held out.
# Usage: nice -n 15 python -I k56_factory.py XMAX OUTDIR.  Log markers: START / CKPT / RESULT.
import sys, os, time, math, shutil, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from k56_lib import *
XMAX = int(sys.argv[1]); OUT = sys.argv[2]; os.makedirs(OUT, exist_ok=True)
SEG = 2 * 10**6; CAP0 = 120; CAP1 = 30
NL = [-1, 2, 3, 5, 6, 7, -7, 10, 11, 13, 389, -389]
LOG = open(os.path.join(OUT, 'factory.log'), 'a')
def log(s):
    LOG.write(time.strftime('%H:%M:%S ') + s + '\n'); LOG.flush()
log('START factory D1-K56 XMAX=%d pid=%d %s' % (XMAX, os.getpid(), time.strftime('%Y-%m-%d %H:%M:%S %z')))
pari, E = pari_setup()
cells = collections.defaultdict(lambda: collections.deque(maxlen=CAP0))
cells1 = collections.defaultdict(lambda: collections.deque(maxlen=CAP1))
count = collections.Counter()
dzeros = []; nprimes = 0; nord = 0
base = small_primes(int(XMAX ** .5) + 2)
def planted(a, p):
    d = (a * a + 5) % p
    return None if d == 0 else (a**3 - 7 * a + 11) * pow(d, -1, p) % p
lo = 5; stop = 'DONE'; nextck = 10**7
while lo < XMAX:
    hi = min(lo + SEG, XMAX)
    if shutil.disk_usage('/').free < 1.5e9: stop = 'DISK'; break
    P = [p for p in primes_range(lo, hi, base) if p != 389]
    pairs = [(p, int(pari.ellap(E, p))) for p in P]
    A = run_A(pairs)
    for (p, a) in pairs:
        nprimes += 1
        r = A.get(p)
        if r is None or r[0] != 'O': continue
        nord += 1
        _, h1, h2, h3, D = r
        if D == 0: dzeros.append(p); log('DZERO p=%d a_p=%d' % (p, a))
        if abs(a) > 200: continue
        H12 = (h3 - h1 - h2) * (p + 1) // 2 % p
        qs = {1: 1}
        for n in (2, 3, 5): qs[n] = qp(n, p)
        for (xn, xv) in (('D', D), ('h1', h1), ('H12', H12)):
            for n in (1, 2, 3, 5):
                if qs[n] == 0: continue
                v = xv if n == 1 else xv * pow(qs[n], -1, p) % p
                k = ('F0', xn, n, a); cells[k].append((p, v)); count[k] += 1
        pv = planted(a, p)
        if pv is not None:
            k = ('RED', 'plant', 1, a); cells[k].append((p, pv)); count[k] += 1
        if abs(a) <= 30:
            for N in range(3, 49):
                k = ('F1', N, p % N, a); cells1[k].append((p, D)); count[k] += 1
            for n in NL:
                k = ('F2', n, pow(n % p, (p - 1) // 2, p) == 1, a); cells1[k].append((p, D)); count[k] += 1
    lo = hi
    if lo >= nextck:
        log('CKPT reached=%d primes=%d ordinary=%d Dzeros=%s cells=%d+%d' % (lo, nprimes, nord, dzeros, len(cells), len(cells1)))
        nextck += 10**7
# KILL + RANK
gen = surv = thin = killed = tbd = redfail = redsurv = 0; minB0 = None
S = open(os.path.join(OUT, 'factory_survivors.tsv'), 'w'); C = open(os.path.join(OUT, 'cert_F0_D.tsv'), 'w')
C.write('# a n_primes_total n_used log10_B heldout_p heldout_D wang_candidate (F0, X=D, T=1): no rational of height < B fits\n')
for store in (cells, cells1):
    for k, dq in store.items():
        lst = list(dq); red = k[0] == 'RED'
        if not red: gen += 1
        if len(lst) < 3:
            if not red: thin += 1
            continue
        use, held = lst[:-2], lst[-2:]
        X, M = crt(use); B = math.isqrt(M // 2)
        ra = wang(X, M, B)
        rb = pari.bestappr(pari.Mod(X, M), B)
        rb = None if rb.type() not in ('t_INT', 't_FRAC') else (int(pari.numerator(rb)), int(pari.denominator(rb)))
        ok = ra is not None and all((ra[0] - ra[1] * v) % p == 0 for (p, v) in held)
        okb = rb is not None and all((rb[0] - rb[1] * v) % p == 0 for (p, v) in held)
        if ok != okb and not red: tbd += 1          # T-A / T-B DECISION disagreement (killed vs survives)
        if red:
            a = k[3]; u, w = a**3 - 7 * a + 11, a * a + 5; g = math.gcd(u, w); hgt = max(abs(u), w) // g
            if ok: redsurv += 1
            elif hgt < B: redfail += 1
            continue
        if ok: surv += 1; S.write('%s\t%d\t%s\n' % (k, count[k], ra))
        else:
            killed += 1
            if k[0] == 'F0' and k[1] == 'D' and k[2] == 1:
                lb = len(str(B)) - 1
                if abs(k[3]) <= 50: minB0 = lb if minB0 is None else min(minB0, lb)
                C.write('%d %d %d %d %s %s %s\n' % (k[3], count[k], len(use), lb, [h[0] for h in held], [h[1] for h in held], ra))
S.close(); C.close()
log('SUMMARY reached=%d primes=%d ordinary=%d D_zeros=%s generated=%d testable=%d thin=%d killed=%d survivors=%d TA_TB_decision_disagree=%d '
    'min_log10_B_F0D(|a|<=50)=%s RED_planted_survivors=%d RED_fail=%d' % (lo, nprimes, nord, dzeros, gen, gen - thin, thin, killed, surv, tbd, minB0, redsurv, redfail))
log('RESULT factory D1-K56 generated=%d survivors=%d largest_p_bound=%d stop=%s %s' % (gen, surv, lo, stop, time.strftime('%Y-%m-%d %H:%M:%S %z')))
