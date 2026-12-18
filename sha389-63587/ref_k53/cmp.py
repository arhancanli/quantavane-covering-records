# cmp.py (REFEREE K-53): referee's T (refT.c) vs the queue's H/G records; plus K53-C congruence T2 == 8 (a_p - 1)^2 D(p) with refD.
import json, re, sys
sys.argv = ['x', 'none']; exec(open('refD.py').read().split("if __name__")[0])
rec = {}
for d in ['../full/runs/b210_20261216/fastq_main', '../k53/fq54583', '../k53/fq_after']:
    for l in open(d + '/fastq.jsonl'):
        r = json.loads(l); h = r['H'].split()
        if len(h) == 7: rec.setdefault(r['p'], set()).add(tuple(map(int, h[1:5])))
ok = bad = 0; cong = 0; rows = []
for l in open('refT_sample.out'):
    m = re.match(r'REFT p=(\d+) T=(\d+) (\d+) (\d+) (\d+) exactsum=(-?\d+) full=(\d)', l)
    if not m: continue
    p = int(m[1]); T = tuple(map(int, m.groups()[1:5])); R = rec.get(p, set())
    same = R == {T}; ok += same; bad += not same
    d, ap = D(p); c = (T[2] - 8 * (ap - 1)**2 * d) % p == 0; cong += c
    rows.append(f"{p} full={m[7]} T={T} records={sorted(R)} match={same} exact={m[6]} a_p={ap} T2!=0:{T[2] % p != 0} D={d} K53C={c}")
print('\n'.join(rows))
print(f"RESULT REF-CMP lines={ok + bad} match={ok} mismatch={bad} K53C_congruence={cong}/{ok + bad}")
