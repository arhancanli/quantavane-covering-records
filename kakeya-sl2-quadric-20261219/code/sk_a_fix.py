# Program A addendum: (1) Part 1 rerun with random scalings of u, w (so alpha != 1); (2) dump F_q optimal Kakeya sets as matrices.
import sys, json, random, itertools
from fractions import Fraction as Fr
sys.argv = ['x', '/dev/null']
src = open('sk_a.py').read().split('# ---------- Part 2')[0]   # reuse only Part-1 helper definitions
exec(src.split('rng = random.Random(20261219)')[0])
rng = random.Random(77)
def line_scaled(g, u):
    c = Fr(rng.choice([-3,-2,-1,1,2,3,5]), rng.choice([1,2,3])); u = (u[0]*Fr(rng.choice([1,2,-1,3])), u[1]*1)
    ginv = ((g[1][1], -g[0][1]), (-g[1][0], g[0][0])); v = mat_vec(ginv, u); w = (c*v[1], -c*v[0])
    gw = mat_vec(g, perp(w)); al = gw[0]/u[0] if u[0] != 0 else gw[1]/u[1]
    assert gw == (al*u[0], al*u[1]); return (u, w, al, g)
tot = ag = r1 = r2 = mt = 0; alphas = set()
for trial in range(4000):
    if trial % 2 == 0:
        g = rand_sl2(rng); L1 = line_scaled(g, (Fr(1), Fr(rng.randint(-5,5),rng.randint(1,3)))); L2 = line_scaled(g, (Fr(1), Fr(rng.randint(-5,5),rng.randint(1,3))))
    else:
        L1 = line_scaled(rand_sl2(rng), (Fr(1), Fr(rng.randint(-5,5),rng.randint(1,3)))); L2 = line_scaled(rand_sl2(rng), (Fr(1), Fr(rng.randint(-5,5),rng.randint(1,3))))
    gm = meet_geom(L1, L2)
    if gm is None or br(L1[0],L2[0]) == 0 or br(L1[1],L2[1]) == 0: continue
    alphas.add(L1[2]); tot += 1; mt += gm; ag += gm == crit(L1,L2); r1 += gm == crit(L1,L2,1); r2 += gm == crit(L1,L2,2)
print('RESULT part1b criterion pairs=%d meeting=%d fails=%d red_sign_fails=%d red_ratio_fails=%d distinct_alpha=%d' % (tot, mt, tot-ag, tot-r1, tot-r2, len(alphas)))
R = json.load(open('sk_a_out.json'))
def br2(v,w): return v[0]*w[1]-v[1]*w[0]
out = {}
for row in R['part3']:
    q = row['q']
    P1 = [(1,x) for x in range(q)] + [(0,1)]
    pts = [(a,b,c,d) for a in range(q) for b in range(q) for c in range(q) for d in range(q) if (a*d-b*c) % q == 1]
    dirs = [(u,w) for u in P1 for w in P1]; chosen = []
    for (u,w), al in zip(dirs, row['argmin']):
        al += 1; wp = (-w[1] % q, w[0] % q)
        chosen.append([p for p in pts if ((p[0]*wp[0]+p[1]*wp[1]) % q, (p[2]*wp[0]+p[3]*wp[1]) % q) == ((al*u[0]) % q, (al*u[1]) % q)])
    U = set(p for L in chosen for p in L); out[str(q)] = dict(lines=chosen, union=len(U))
    print('q=%d union of A argmin = %d' % (q, len(U)))
json.dump(out, open('sk_a_fq_sets.json','w'))
