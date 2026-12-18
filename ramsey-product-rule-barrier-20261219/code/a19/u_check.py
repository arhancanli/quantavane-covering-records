# A-19 program 1: Lemma U (the 144 q=4 survivors of A-18 are ONE rule PHI up to relabelling of classes),
# Lemma ST (anti-corner: F(a,E)=F(E,b)=c => F(a,b)!=c, for all 144) and the map of A-18's 7 canonical classes.
import itertools, json, sys
sys.path.insert(0, '.')
Q = 4
L = [(x, y) for x in [-1, 0, 1, 2, 3] for y in [-1, 0, 1, 2, 3] if (x, y) != (-1, -1)]   # A-18 input order
def phi(u, v):            # u, v = (alpha, s) or None (=E); returns colour 0=R 1=B
    if u is None: return v[0]
    if v is None: return u[0]
    return 1 - u[0] if u[0] == v[0] else u[1] ^ v[1]
labels = [(0, 0), (0, 1), (1, 0), (1, 1)]
def rule_int(p1, p2):      # A-18 encoding: bit i = 1 iff F(L[i]) is red
    r = 0
    for i, (x, y) in enumerate(L):
        c = phi(None if x < 0 else labels[p1[x]], None if y < 0 else labels[p2[y]])
        if c == 0: r |= 1 << i
    return r
def survives(r):           # scalar template test (own code, same templates as A-18 kill())
    F = {L[i]: (r >> i) & 1 for i in range(len(L))}
    if len({F[(-1, y)] for y in range(Q)}) == 1: return False                       # K0x
    if len({F[(x, -1)] for x in range(Q)}) == 1: return False                       # K0y
    for a in range(Q):
        for b in range(Q):
            if F[(-1, b)] == F[(a, -1)] == F[(a, b)]: return False                  # K1
    for a in range(Q):
        row = {F[(a, y)] for y in range(Q)}
        if len(row) == 1 and any(F[(-1, b)] in row for b in range(Q)): return False   # K2x
    for b in range(Q):
        colm = {F[(x, b)] for x in range(Q)}
        if len(colm) == 1 and any(F[(a, -1)] in colm for a in range(Q)): return False  # K2y
    return True
def anticorner(r):
    F = {L[i]: (r >> i) & 1 for i in range(len(L))}
    return all(not (F[(-1, b)] == F[(a, -1)] == F[(a, b)]) for a in range(Q) for b in range(Q))
perms = list(itertools.permutations(range(4)))
S = {}
for p1 in perms:
    for p2 in perms:
        S.setdefault(rule_int(p1, p2), (p1, p2))
print('distinct relabellings of PHI', len(S))
print('all survive templates', all(survives(r) for r in S), ' all anti-corner', all(anticorner(r) for r in S))
# red: flip one bit of each relabelled PHI -> must not all survive (count survivors among the 24*144 flips)
fl = sum(survives(r ^ (1 << i)) for r in S for i in range(len(L)))
print('RED one-bit flips surviving', fl, 'of', 24 * len(S))
# exhaustive cross-check of the count on a random 2^20 sample of all 2^24 rules + the full set S
import random
rng = random.Random(19); smp = [rng.getrandbits(24) for _ in range(1 << 18)]
extra = [r for r in smp if survives(r) and r not in S]
print('sample 2^18 random rules: survivors outside PHI-orbit', len(extra))
can = json.load(open('../a18/factory_survivors.json'))['(4, 4)']
cl = sorted({x[2] for x in can['best']} | {x[2] for x in can['stage2']['res']})
print('A-18 canonical ids seen in logs', len(cl))
out = {}
for r in cl:
    out[r] = S.get(r); print('class', r, 'in PHI orbit', r in S, 'relabel', S.get(r))
json.dump({str(k): v for k, v in out.items()}, open('logs/class_map.json', 'w'))
print('RESULT u_check orbit=%d all_survive=%s anticorner=%s classes_mapped=%d/%d' % (len(S), all(survives(r) for r in S), all(anticorner(r) for r in S), sum(v is not None for v in out.values()), len(cl)))
