"""k53_factory.py (D1 BSD K-53, 18 Dec 2026). ONE detached process: census + candidate-statement factory for 389a1.
Usage: python -I k53_factory.py PMAX TLIM_MIN [P0]      (run from the k53 directory; bin/k53_eds must exist)
Phase A (grammar factory): candidate p-INDEPENDENT controllers  X(p) * m^k * a_p^j * (a_p - 1)^i == c * q_p(n)^e (mod p),
  X in {D, h1, h2}, n in 1..1000 (n = 1: no Fermat quotient), k 0..4, j 0..2, i 0..2, e 1..2, c a fixed small rational
  (rational reconstruction at one prime, then checked at every ordinary prime 5 < p < 20000).  Survivors = candidates never killed.
Phase B (census, program A = bin/k53_eds, EDS mod p^2): for every prime 5 <= p <= PMAX (p != 389) in blocks: a_p (PARI ellap),
  D(p) (regulator mod p, Lemma FQ), local classes (Lemma LOC), INVENT-A value qv. Per-prime statements tested:
  U_D   "D(p) != 0 for every ordinary non-anomalous p != 16231"   U_EW2 "no p with two of P1, P2, P1+P2 in pE(Q_p)"
  INV_A "qv == 0 mod p for every ordinary p" (height vanishes on the local-divisibility line).
Gates: free disk >= 1.5 GB (else STOP), nice 15 (set by launcher), memory small. Output: out/census.log (START/CKPT/RESULT),
out/events.tsv (D zeros, EW, qv zeros, anomalous/ERR), out/small_D.tsv (p < 20000), out/factory_survivors.tsv."""
import sys, os, time, math, shutil, subprocess
from fractions import Fraction
import cypari2
pari = cypari2.Pari(); pari.allocatemem(256 * 10**6)
PMAX = int(sys.argv[1]); TLIM = float(sys.argv[2]) * 60; P0 = int(sys.argv[3]) if len(sys.argv) > 3 else 5
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'out'); TMP = os.path.join(OUT, 'tmp')
os.makedirs(TMP, exist_ok=True)
LOG = open(os.path.join(OUT, 'census.log'), 'a', buffering=1); EV = open(os.path.join(OUT, 'events.tsv'), 'a', buffering=1)
t0 = time.time()
def log(s): LOG.write(s + '\n')
log(f"START {time.strftime('%F %T %z')} pid={os.getpid()} PMAX={PMAX} TLIM_min={TLIM/60:.0f} P0={P0}")
E = pari('ellinit([0,1,1,-2,0])')

def block(a, b):
    v = pari(f'primes([{a},{b}])'); ps = [int(x) for x in v]
    ps = [p for p in ps if p >= 5 and p != 389]
    if not ps: return []
    aps = [int(x) for x in pari.apply(pari('p->ellap(ellinit([0,1,1,-2,0]),p)'), pari(ps))] if False else [int(pari.ellap(E, p)) for p in ps]
    fi = os.path.join(TMP, f'in_{a}.txt'); fo = os.path.join(TMP, f'out_{a}.txt')
    with open(fi, 'w') as f: f.write(''.join(f'{p} {ap}\n' for p, ap in zip(ps, aps)))
    with open(fi) as fin, open(fo, 'w') as fout: subprocess.run([os.path.join(HERE, 'bin', 'k53_eds')], stdin=fin, stdout=fout, check=True)
    rows = [l.split() for l in open(fo)]
    os.remove(fi); os.remove(fo)
    return rows

# ---------------- statistics
st = dict(n=0, nO=0, nS=0, nA=0, err=0, expD=0.0, Dz=[], qvz=[], ew=[[], [], []], ew2=[], hist=[0] * 10)
small = open(os.path.join(OUT, 'small_D.tsv'), 'w')
def absorb(rows):
    for r in rows:
        p = int(r[0]); ap = int(r[1]); k = r[2]; st['n'] += 1
        if k == 'A': st['nA'] += 1; EV.write(f'ANOM\t{p}\t{ap}\n'); continue
        if r[3] == 'ERR': st['err'] += 1; EV.write('ERR\t' + ' '.join(r) + '\n'); continue
        h1, h2, h3, D, t1, t2, t12, qv, e1, e2, e3 = map(int, r[3:14])
        for i, e in enumerate((e1, e2, e3)):
            if e: st['ew'][i].append(p); EV.write(f'EW{i+1}\t{p}\t{k}\n')
        if e1 + e2 + e3 >= 2: st['ew2'].append(p); EV.write(f'EW2\t{p}\t{k}\n')
        if k == 'S': st['nS'] += 1; continue
        st['nO'] += 1; st['expD'] += 1.0 / p
        st['hist'][min(9, 10 * D // p)] += 1
        if D == 0: st['Dz'].append(p); EV.write(f'DZERO\t{p}\t{ap}\n')
        if qv == 0: st['qvz'].append(p); EV.write(f'QVZERO\t{p}\t{ap}\n')
        if p < 20000: small.write(f'{p}\t{ap}\t{D}\t{h1}\t{h2}\t{h3}\n')

# ---------------- Phase A: grammar factory on p < 20000
rowsA = block(P0, 20000); absorb(rowsA); small.close()
data = [(int(r[0]), int(r[1]), int(r[6]), int(r[3]), int(r[4])) for r in rowsA if r[2] == 'O' and r[3] != 'ERR']
def ratrec(r, p):
    B = int(math.isqrt(p // 2)); a0, a1, b0, b1 = p, r % p, 0, 1
    while a1 > B: q = a0 // a1; a0, a1, b0, b1 = a1, a0 - q * a1, b1, b0 - q * b1
    return Fraction(a1, b1) if b1 != 0 and abs(b1) <= B and math.gcd(a1, abs(b1)) == 1 else None
qc = {}
def qp(n, p):
    key = (n, p)
    if key not in qc: qc[key] = ((pow(n, p - 1, p * p) - 1) // p) % p
    return qc[key]
G = 0; S = 0; surv = open(os.path.join(OUT, 'factory_survivors.tsv'), 'w')
big = [d for d in data if d[0] > 15000][:3] + [d for d in data if d[0] > 5000][:2]
for X in (2, 3, 4):           # index in data tuple: 2 = D, 3 = h1, 4 = h2
    for n in range(1, 1001):
        for e in ((1,) if n == 1 else (1, 2)):
            for k in range(5):
                for j in range(3):
                    for i in range(3):
                        G += 1
                        def val(d):
                            p, ap = d[0], d[1]; m = p + 1 - ap
                            lhs = d[X] * pow(m, k, p) * pow(ap, j, p) * pow(ap - 1, i, p) % p
                            rhs = pow(qp(n, p), e, p) if n > 1 else 1
                            return None if rhs == 0 else lhs * pow(rhs, -1, p) % p
                        c = None
                        for d in big:
                            v = val(d)
                            if v is not None: c = ratrec(v, d[0]); break
                        if c is None: continue
                        ok = 0; dead = False
                        for d in data:
                            v = val(d)
                            if v is None: continue
                            p = d[0]
                            if c.denominator % p == 0: continue
                            if v != c.numerator * pow(c.denominator, -1, p) % p: dead = True; break
                            ok += 1
                        if not dead and ok >= 50:
                            S += 1; surv.write(f'{"XDhh"[X]}\tn={n}\te={e}\tk={k}\tj={j}\ti={i}\tc={c}\tchecked={ok}\n')
surv.close()
log(f"PHASEA {time.strftime('%T')} grammar candidates generated={G} survivors={S} primes_used={len(data)} (ordinary 5<p<20000)")

# ---------------- Phase B: census
a = 20001 if P0 < 20000 else P0; BS = 200000; stop = 'PMAX'
while a <= PMAX:
    free = shutil.disk_usage(OUT).free
    if free < 1.5 * 2**30: stop = f'DISK({free>>20}MB)'; break
    if time.time() - t0 > TLIM: stop = 'TIME'; break
    b = min(PMAX, a + BS - 1); absorb(block(a, b)); a = b + 1
    log(f"CKPT {time.strftime('%T')} reached={b} primes={st['n']} ord={st['nO']} ss={st['nS']} anom={st['nA']} err={st['err']} "
        f"Dzeros={st['Dz']} qvzeros={len(st['qvz'])} ew2={st['ew2']} expD={st['expD']:.4f}")
reached = a - 1
U_D = all(p == 16231 for p in st['Dz']); U_EW2 = not st['ew2']; INV_A = len(st['qvz']) == st['nO']
cands = 3 + G; survs = S + U_D + U_EW2 + INV_A
chi2 = sum((h - st['nO'] / 10) ** 2 / (st['nO'] / 10) for h in st['hist'])
log(f"SUMMARY reached={reached} stop={stop} ordinary={st['nO']} supersingular={st['nS']} anomalous={st['nA']} err={st['err']} "
    f"D_zeros={st['Dz']} expected_D_zeros={st['expD']:.4f} D_decile_chi2(9df)={chi2:.2f} hist={st['hist']} "
    f"qv_zeros={len(st['qvz'])}/{st['nO']} first_qv_zeros={st['qvz'][:12]} EW1={st['ew'][0][:20]} EW2pt={st['ew'][1][:20]} "
    f"EW3={st['ew'][2][:20]} doubleEW={st['ew2']} U_D={U_D} U_EW2={U_EW2} INV_A={INV_A}")
log(f"RESULT factory D1-K53 generated={cands} survivors={survs} largest_p={reached} stop={stop} {time.strftime('%F %T %z')}")
