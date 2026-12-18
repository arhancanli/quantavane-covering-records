"""k53_cmp.py (K-53): (1) L-side vs height-side congruence c_2 == K * eps_p * D(p) (mod p), eps_p = (1 - 1/a_p)^2, on every
prime certified by the fast queue (Theorem 1 T_2 from programs H and G, modular symbols) against D(p) from program A (EDS mod p^2);
(2) contiguity of the certified list after adding K-53's own certificate(s).
Usage: python -I k53_cmp.py  -> RESULT K53-CMP ... and RESULT K53-CONTIG ..."""
import json, os, subprocess, collections, cypari2
pari = cypari2.Pari(); E = pari('ellinit([0,1,1,-2,0])')
B = '$BSD'
recs = {}
for d in (B + '/full/runs/b210_20261216/fastq_main', B + '/k53/fq54583'):
    for l in open(d + '/fastq.jsonl'):
        r = json.loads(l); h = r['H'].split(); g = r['G'].split()
        if len(h) == 7 and len(g) == 7 and h[1:5] == g[1:5]: recs[int(h[0])] = int(h[3])
ps = sorted(recs); aps = {p: int(pari.ellap(E, p)) for p in ps}
inp = ''.join(f'{p} {aps[p]}\n' for p in ps)
out = subprocess.run([B + '/k53/bin/k53_eds'], input=inp, capture_output=True, text=True).stdout.split('\n')
cnt = collections.Counter(); ex = []
for l in out:
    r = l.split()
    if len(r) < 14: continue
    p, ap, D = int(r[0]), int(r[1]), int(r[6]); T2 = recs[p] % p
    if D == 0 or ap % p == 0: ex.append(p); continue
    eps = pow(1 - pow(ap, -1, p), 2, p)
    K = T2 * pow(eps * D, -1, p) % p
    cnt[K if K < 100 else (K - p if p - K < 100 else 'other')] += 1
print(f"RESULT K53-CMP primes={sum(cnt.values())} range=[{ps[0]},{ps[-1]}] K_values={dict(cnt)} excluded(D=0 or ss)={ex}")
cert = set(int(x) for x in open(B + '/full/runs/b214_20261218/certified_primes.txt'))
mine = set(int(x) for x in open(B + '/k53/fq54583/certified_primes.txt'))
allc = cert | mine | {16231}   # 16,231: K-35/K-36 (refereed), published record
pr = [int(x) for x in pari('primes([2,100000])')]
first = next(p for p in pr if p not in allc)
print(f"RESULT K53-CONTIG published={len(cert)} k53_new={sorted(mine - cert)} smallest_uncertified={first} "
      f"=> every prime p < {first} certified (largest below: {max(p for p in pr if p < first)}); certified_above={sum(1 for p in allc if p > first)}")
# normalisation fit: T2 == K * D * a_p^j * (a_p - 1)^i (mod p) with one constant K for every prime
rows = [(int(r[0]), int(r[1]), int(r[6])) for r in (l.split() for l in out) if len(r) >= 14]
best = []
for j in range(-4, 5):
    for i in range(-4, 5):
        c = collections.Counter()
        for p, ap, D in rows:
            v = recs[p] * pow(D * pow(ap, j, p) * pow(ap - 1, i, p) % p, -1, p) % p
            c[v if v < 1000 else v - p if p - v < 1000 else 'other'] += 1
        top = c.most_common(1)[0]
        best.append((top[1], j, i, top[0]))
best.sort(reverse=True)
print("RESULT K53-FIT best (count, j, i, K) =", best[:3], "of", len(rows))
