"""Referee (18 Dec 2026 evening): independent ES checks. Own code, from definitions.
Usage: python -I ref_es.py ESDIR
"""
import sys, json, itertools as it
from pysat.solvers import Solver

D = sys.argv[1]
def load(path):
    pts = []
    for ln in open(path):
        t = ln.split()
        if not t: continue
        pts.append((int(t[-2]), int(t[-1])))
    return pts

def orient(a, b, c):
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])

def inside(P, x, u, v, w):  # strict, general position
    s1 = orient(P[u], P[v], P[x]) > 0; s2 = orient(P[v], P[w], P[x]) > 0; s3 = orient(P[w], P[u], P[x]) > 0
    return s1 == s2 == s3

def convex_set(P, Q, c4):
    return all(c4[q] for q in it.combinations(Q, 4))

def conv4_table(P):
    c4 = {}
    for q in it.combinations(range(len(P)), 4):
        ok = True
        for i in range(4):
            rest = [q[j] for j in range(4) if j != i]
            if inside(P, q[i], *rest): ok = False; break
        c4[q] = ok
    return c4

def gp_check(P):
    xs = [p[0] for p in P]
    col = sum(1 for t in it.combinations(range(len(P)), 3) if orient(P[t[0]], P[t[1]], P[t[2]]) == 0)
    return col, len(set(xs)) == len(xs), xs == sorted(xs)

def max_gon(P, c4, upto):
    n = len(P); best = 3
    for k in range(4, upto + 1):
        if any(convex_set(P, Q, c4) for Q in it.combinations(range(n), k)): best = k
        else: break
    return best

out = []
# ---------- (1) S16
S = load(f"{D}/runs/es14_20261218/ce16_real.txt")
col, distinct_x, sorted_x = gp_check(S)
c4 = conv4_table(S)
mg = max_gon(S, c4, 6)
out.append(f"S16: n={len(S)} collinear_triples={col} distinct_x={distinct_x} file_sorted_by_x={sorted_x} largest_convex={mg}")
# PART*(6) in x-order. cup: all triples (i<j<k in x-order) orient>0 ; cap: <0. check both conventions
order = sorted(range(16), key=lambda i: S[i][0])
def ischain(Q, sgn):
    Q = sorted(Q, key=lambda i: S[i][0])
    return all((orient(S[a], S[b], S[c]) > 0) == (sgn > 0) for a, b, c in it.combinations(Q, 3))
def free(Q, k, sgn):  # no k-chain of sign sgn inside Q
    return not any(ischain(R, sgn) for R in it.combinations(Q, k))
for cup in (1, -1):
    cap = -cup
    n = 6
    # sizes forced: |P_a| <= C(4, a-2) and sum = 16 -> 1,4,6,4,1. Exhaustive over P_4, then P_3, P_5, singletons.
    count_free6 = 0; found = 0
    for P4 in it.combinations(range(16), 6):
        if not (free(P4, 4, cup) and free(P4, 4, cap)): continue
        count_free6 += 1
        rest = [i for i in range(16) if i not in P4]
        for P3 in it.combinations(rest, 4):   # type a=3: no 3-cup, no 5-cap
            if not (free(P3, 3, cup) and free(P3, 5, cap)): continue
            rest2 = [i for i in rest if i not in P3]
            for P5 in it.combinations(rest2, 4):  # a=5: no 5-cup, no 3-cap
                if free(P5, 5, cup) and free(P5, 3, cap):
                    found += 1  # remaining two singletons are always fine (a=2: no 2-cup; a=6: no 2-cap)
    out.append(f"S16 PART* x-order cup_sign={cup}: free 6-sets (no 4-cup,no 4-cap)={count_free6} partitions_found={found}")
# Obs 5 colourings on S16 (string index = file order = x order)
def check_col(P, s, k):  # each class has no k-gon
    cc = conv4_table(P); bad = 0; sizes = {}
    for c in set(s):
        cls = [i for i in range(len(P)) if s[i] == c]; sizes[c] = len(cls)
        if k == 4: bad += sum(1 for Q in it.combinations(cls, 4) if cc[Q])
        else: bad += sum(1 for Q in it.combinations(cls, k) if convex_set(P, Q, cc))
    return bad, sizes
out.append(f"S16 SPLIT2 1111011110000000 classes 5-gon count={check_col(S, '1111011110000000', 5)}")
out.append(f"S16 QUAD 3332132221110000 classes convex-quad count={check_col(S, '3332132221110000', 4)}")
E7 = load(f"{D}/runs/constructions/etv_7_7_7.txt")
c47 = conv4_table(E7)
out.append(f"etv_7_7_7: n={len(E7)} gp={gp_check(E7)} has7gon={any(convex_set(E7,Q,c47) for Q in it.combinations(range(32),7))}")
out.append(f"etv_7_7_7 SPLIT2 classes 6-gon count={check_col(E7, '11111011101101001101001000100000', 6)}")

# ---------- (2) HALF certificates, own SAT encoding (signotope + Caratheodory convexity)
def encode(N):
    vid = {}
    def v(key):
        if key not in vid: vid[key] = len(vid) + 1
        return vid[key]
    cl = []
    for t in it.combinations(range(N), 3): v(('t',) + t)
    def chi_lit(a, b, c):  # literal meaning orientation(a,b,c)=+ for arbitrary order
        s = sorted((a, b, c)); perm = [s.index(a), s.index(b), s.index(c)]
        inv = sum(1 for i in range(3) for j in range(i+1, 3) if perm[i] > perm[j])
        x = v(('t',) + tuple(s)); return x if inv % 2 == 0 else -x
    for q in it.combinations(range(N), 4):
        a, b, c, d = q
        trip = [(a,b,c), (a,b,d), (a,c,d), (b,c,d)]
        cv = v(('c',) + q)
        for pat in it.product([1, -1], repeat=4):
            changes = sum(1 for i in range(3) if pat[i] != pat[i+1])
            lits = [-(v(('t',)+trip[i])) if pat[i] > 0 else v(('t',)+trip[i]) for i in range(4)]  # negation of pattern
            if changes > 1:
                cl.append(lits); continue
            # convexity by Caratheodory from the pattern
            sign = {trip[i]: pat[i] for i in range(4)}
            def o(x, y, z):
                s = sorted((x, y, z)); perm = [s.index(x), s.index(y), s.index(z)]
                inv = sum(1 for i in range(3) for j in range(i+1, 3) if perm[i] > perm[j])
                return sign[tuple(s)] * (1 if inv % 2 == 0 else -1)
            conv = True
            for i in range(4):
                x = q[i]; u, w_, z = [q[j] for j in range(4) if j != i]
                if o(u, w_, x) == o(w_, z, x) == o(z, u, x): conv = False
            cl.append(lits + ([cv] if conv else [-cv]))
    return v, cl
def gon_free(v, N, k):
    return [[-v(('c',) + q) for q in it.combinations(Q, 4)] for Q in it.combinations(range(N), k)]
def solve(cl):
    with Solver(name='cadical153', bootstrap_with=cl) as s:
        return s.solve()
# sanity: ES(4)=5, ES(5)=9, 16-point hexagon-free exists; count convex patterns
v, cl = encode(4); out.append("sanity 4-gon: N=4 has 4-gon-free:" + str(solve(cl + gon_free(v, 4, 4))))
for N, k in [(4, 4), (5, 4), (8, 5), (9, 5)]:
    v, cl = encode(N); out.append(f"sanity N={N} {k}-gon-free SAT={solve(cl + gon_free(v, N, k))}")
for N in range(9, 13):
    fam = json.load(open(f"{D}/runs/es15_20261218/half_fam_N{N}_n6.json"))
    Ts = fam["T"]; need = -(-N // 2)
    sizes_ok = all(len(set(T)) >= need and all(0 <= i < N for i in T) for T in Ts)
    v, cl = encode(N); base = cl + gon_free(v, N, 6)
    def pent_cls(Tlist):
        extra = []
        for ti, T in enumerate(Tlist):
            gs = []
            for P in it.combinations(sorted(T), 5):
                g = v(('g', ti) + P); gs.append(g)
                for q in it.combinations(P, 4): extra.append([-g, v(('c',) + q)])
            extra.append(gs)
        return extra
    r = solve(base + pent_cls(Ts))
    red = solve(base + pent_cls(Ts[:-4]))
    out.append(f"HALF cert N={N}: |fam|={len(Ts)} need={need} sizes_ok={sizes_ok} SAT(no hexagon & every T has pentagon)={r} [expect False]; red drop4 SAT={red}")
print("\n".join(out))
