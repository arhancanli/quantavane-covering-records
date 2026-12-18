# A-19 program 2 (independent of a19lib's PHI code): uses A-18's own product() and mcq() on cyclotomic Z_17 seeds,
# (i) checks every A-18 canonical class rule gives exactly the colouring of PHI on relabelled seeds (pure Python PHI),
# (ii) brute-force mono-corner count = 0 for all 144 orbit rules on random 4-state seeds; RED: random non-orbit rules,
# (iii) libmc omega == A-18 mcq omega on random graphs and on the 7 class products (N = 289).
import sys, json, random, itertools
sys.path.insert(0, '../a18'); sys.path.insert(0, '.')
import factory as F18
import numpy as np, a19lib as L
cm = json.load(open('logs/class_map.json'))
labels = [(0, 0), (0, 1), (1, 0), (1, 1)]
M = F18.cyc(17, 4); Lin, ix = F18.inputs(4, 4)
def phi(u, v):
    if u is None and v is None: return None
    if u is None: return v[0]
    if v is None: return u[0]
    return 1 - u[0] if u[0] == v[0] else u[1] ^ v[1]
bad = 0; om_ok = 0
for r, (p1, p2) in cm.items():
    r = int(r); rb = [(r >> i) & 1 for i in range(len(Lin))]
    for u in range(289):
        x, y = divmod(u, 17)
        for v in range(289):
            if u == v: continue
            x2, y2 = divmod(v, 17); a, b = M[x][x2], M[y][y2]
            red18 = rb[ix[(a, b)]]
            c = phi(None if a < 0 else labels[p1[a]], None if b < 0 else labels[p2[b]])
            bad += (red18 != (c == 0))
    wr, wb = F18.product(r, Lin, ix, M, M)
    Cm = -np.ones((289, 289), dtype=np.int8)
    for u in range(289):
        x, y = divmod(u, 17)
        for v in range(289):
            if u != v: Cm[u, v] = 1 - rb[ix[(M[x][u % 17 * 0 + v // 17], 0)]] if False else 1 - rb[ix[(M[x][v // 17], M[y][v % 17])]]
    o = [L.omega(Cm == c)[0] for c in (0, 1)]
    om_ok += (o == [wr, wb]); print('class', r, 'A18 mcq', (wr, wb), 'libmc', o, flush=True)
print('colouring mismatches', bad)
# (ii) corners
rng = random.Random(5)
def seed(n):
    C = [[-1] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n): C[i][j] = C[j][i] = rng.randrange(4)
    return C
orbit = set()
for q1 in itertools.permutations(range(4)):
    for q2 in itertools.permutations(range(4)):
        orbit.add(tuple(tuple(phi(None if a < 0 else labels[q1[a]], None if b < 0 else labels[q2[b]]) for b in range(-1, 4)) for a in range(-1, 4)))
def corners(T, A, B):
    n1, n2 = len(A), len(B); cnt = 0
    for x in range(n1):
        for x2 in range(n1):
            if x2 == x: continue
            for y in range(n2):
                for y2 in range(n2):
                    if y2 == y: continue
                    c1 = T[0][B[y][y2] + 1]; c2 = T[A[x][x2] + 1][0]; c3 = T[A[x][x2] + 1][B[y2][y] + 1]
                    cnt += (c1 == c2 == c3)
    return cnt
A, B = seed(6), seed(7)
tot = sum(corners(T, A, B) for T in orbit)
red = 0; nred = 0
while nred < 200:
    T = tuple(tuple(None if (a, b) == (-1, -1) else rng.randrange(2) for b in range(-1, 4)) for a in range(-1, 4))
    if T in orbit: continue
    nred += 1; red += corners(T, A, B) > 0
print('orbit size', len(orbit), 'mono corners over all 144 rules', tot, 'RED random non-orbit rules with corners', red, '/', nred)
# (iii) random graphs
ok = 0
for t in range(30):
    n = rng.randrange(30, 90); Mr = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < .5: Mr[i, j] = Mr[j, i] = True
    adj = [int(sum(1 << j for j in range(n) if Mr[i, j])) for i in range(n)]
    ok += F18.mcq(adj, (1 << n) - 1) == L.omega(Mr)[0]
print('RESULT check2 mismatches=%d class_omega_agree=%d/7 corners=%d red=%d/200 random_omega_agree=%d/30' % (bad, om_ok, tot, red, ok))
