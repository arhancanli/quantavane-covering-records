# UC-56 PROGRAM 1d: DL-point (some single point x with W(F) >= W(F|U-x)) on the two-level killer region F_{k,l} (3 <= k, l <= 9)
# and on three-block nested equal-frequency cones B1 |x (B2 |x G) (threshold families, n <= 13). Floats (lv54.W).
# usage: dlp56.py -> dlp56.log (RESULT line: families, level-rule kills, DL-point kills, min best point margin)
import sys, itertools
import os; HERE = os.path.dirname(os.path.abspath(__file__)) + '/'; sys.path.insert(0, HERE)
sys.path.insert(0, HERE + 'uc56'); sys.path.insert(0, HERE + 'uc54'); sys.path.insert(0, HERE + 'uc47_20261218')
import bc56; import lv54 as L54
W = L54.W
def T(n, r, e): return sorted({t for t in range(1 << n) if bin(t).count('1') >= r} | ({0} if e else set()))
fams = []
for k in range(3, 10):
    for l in range(3, 10): fams.append(('F%d_%d' % (k, l),) + bc56.bcone(T(k, k - 1, 0), k, T(l, l - 1, 1), l))
for (n1, r1), (n2, r2), (n3, r3) in itertools.product([(3, 2), (4, 3), (5, 4)], [(3, 2), (4, 3), (5, 4), (4, 2)], [(3, 2), (4, 3), (5, 4), (5, 3)]):
    G2, nn = bc56.bcone(T(n2, r2, 1), n2, T(n3, r3, 1), n3); fams.append(('N%d%d_%d%d_%d%d' % (n1, r1, n2, r2, n3, r3),) + bc56.bcone(T(n1, r1, 0), n1, G2, nn))
lev = dlk = 0; minb = (9, None)
for name, F, n in fams:
    r = bc56.allW(F, n); U = (1 << n) - 1; WF = r['WF']
    if r['L'] >= 2 and r.get('BLOCK', r['LEVEL']) < -1e-10: lev += 1
    best = max(WF - W(sorted({t & (U ^ (1 << x)) for t in F}), n) for x in range(n))
    if best < -1e-10: dlk += 1; print('DLPOINT KILL', name, best, flush=True)
    if best < minb[0]: minb = (best, name)
print('RESULT dlp56 families=%d level_rule_kills(BLOCK)=%d DLpoint_kills=%d min_best_point_margin=%.6f at %s' % (len(fams), lev, dlk, minb[0], minb[1]), flush=True)
