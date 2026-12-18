# gap.py (REFEREE K-53): union of (published b214 certified list) + {16231 (CERT-R, REFEREE_B215)} + (b210 checker re-run on
# fastq_main + fq54583 + fq_after); own record re-check; every prime <= X covered?
import json, sys, cypari2
gp = cypari2.Pari(); E = gp('ellinit([0,1,1,-2,0])')
X = int(sys.argv[1]); base = set(int(x) for x in open('../full/runs/b214_20261218/certified_primes.txt').read().split())
new = set(int(x) for x in open('ref_cert_new.txt').read().split())
recs = {}
for d in ['../full/runs/b210_20261216/fastq_main', '../k53/fq54583', '../k53/fq_after']:
    for l in open(d + '/fastq.jsonl'):
        try: r = json.loads(l)
        except Exception: continue
        recs.setdefault(r['p'], []).append(r)
# own re-check of every record of every new prime: complete records agree, H=G, exactsum 0, own ellap != 0 mod p, T2 != 0
own_ok, own_bad = set(), []
for p, rs in recs.items():
    full = [r for r in rs if len(r['H'].split()) == 7 and len(r['G'].split()) == 7]
    Ts = set(tuple(r['H'].split()[1:5]) for r in full) | set(tuple(r['G'].split()[1:5]) for r in full)
    ex = all(r['H'].split()[5] == '0' and r['G'].split()[5] == '0' for r in full)
    ap = int(gp.ellap(E, p))
    if full and len(Ts) == 1 and ex and ap % p != 0 and int(next(iter(Ts))[2]) % p != 0: own_ok.add(p)
    else: own_bad.append((p, len(full), len(Ts), ex, ap))
allp = [int(p) for p in gp(f'primes([2, {X}])')]
cov = base | {16231} | new
miss = [p for p in allp if p not in cov]
ss = [p for p in allp if p not in (2, 3, 389) and int(gp.ellap(E, p)) == 0 and p > 48859]
print("BASE", len(base), "NEW", len(new), "new-not-own-ok", sorted(new - own_ok)[:10], "own_bad(first)", own_bad[:6])
print("supersingular in (48859, X]:", ss, "in base:", [p in base for p in ss])
print("new primes <= X not in base:", len([p for p in new if p <= X and p not in base]), "min/max", min(new), max(new))
print(f"RESULT REF-GAP X={X} primes={len(allp)} missing={miss[:10]} count_missing={len(miss)}")
