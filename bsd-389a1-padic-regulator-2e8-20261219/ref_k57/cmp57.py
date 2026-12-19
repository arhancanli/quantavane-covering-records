import sys
ref = {l.split()[0]: l.split() for l in open('ref57_rows.txt')}
p1 = {l.split()[0]: l.split() for l in open('prog1_rows.txt')}
p2 = {l.split()[0]: l.split() for l in open('prog2_rows.txt')}
n = 0; d1 = d2 = 0; ap2 = 0; z = []
for p, r in ref.items():
    n += 1
    a, b = p1[p], p2[p]
    if b[1] != r[1]: ap2 += 1
    if a[3:7] != r[3:7]: d1 += 1
    if b[3:7] != r[3:7]: d2 += 1; print('P2DIFF', p, r[1:7], b[1:9])
    if r[6] == '0': z.append(p)
print('RESULT REF-K57 cmp primes=%d prog1_disagree(h1,h2,h3,D)=%d prog2_disagree=%d prog2_ap_disagree=%d refD_zeros=%s' % (n, d1, d2, ap2, z))
