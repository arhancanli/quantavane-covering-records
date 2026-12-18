# KK-Q4-13 program A: Kakeya for lines of the quadric Z = SL2(R) = {x1x2 - x3x4 = 1} in R^4.
# Part 1 exact meeting criterion; Part 2 real incidence counts (Lemma I) incl. adversarial search;
# Part 3 finite fields: Kakeya sets in SL2(F_q), Dvir bound, exact minima (exhaustive / CP-SAT / HiGHS).
import sys, json, math, random, itertools, time
from fractions import Fraction as Fr
import numpy as np
OUT = sys.argv[1] if len(sys.argv) > 1 else 'sk_a_out.json'
R = {}
def det2(a,b,c,d): return a*d-b*c
def br(v,w): return v[0]*w[1]-v[1]*w[0]
def perp(w): return (-w[1], w[0])
def mat_vec(g,v): return (g[0][0]*v[0]+g[0][1]*v[1], g[1][0]*v[0]+g[1][1]*v[1])
# ---------- Part 1: exact criterion.  Line(u,w,alpha) = {g in SL2 : g w^perp = alpha u}, direction N = u w^T.
def rand_sl2(rng):
    while True:
        a,b,c = [Fr(rng.randint(-6,6), rng.randint(1,4)) for _ in range(3)]
        if a != 0:
            d = (1 + b*c)/a; return ((a,b),(c,d))
def line_through(g, u):
    # direction uw^T with w^T g^{-1} u = 0: w^perp parallel to g^{-1}u ; alpha from g w^perp = alpha u
    ginv = ((g[1][1], -g[0][1]), (-g[1][0], g[0][0]))
    v = mat_vec(ginv, u)          # = w^perp up to scale
    w = (v[1], -v[0])              # perp(w) = (-w1, w0) = (v0, v1) = v
    gw = mat_vec(g, perp(w))
    alpha = gw[0]/u[0] if u[0] != 0 else gw[1]/u[1]
    return (u, w, alpha, g)
def meet_geom(L1, L2):
    # exact: do the lines g1 + t N1 and g2 + s N2 (in R^4) intersect?
    (u1,w1,a1,g1),(u2,w2,a2,g2) = L1, L2
    N1 = [u1[i]*w1[j] for i in range(2) for j in range(2)]
    N2 = [u2[i]*w2[j] for i in range(2) for j in range(2)]
    G1 = [g1[i][j] for i in range(2) for j in range(2)]; G2 = [g2[i][j] for i in range(2) for j in range(2)]
    # solve t N1 - s N2 = G2 - G1 (4 eq, 2 unknowns) exactly
    rhs = [G2[k]-G1[k] for k in range(4)]
    for (i,j) in itertools.combinations(range(4),2):
        D = N1[i]*(-N2[j]) - (-N2[i])*N1[j]
        if D != 0:
            t = (rhs[i]*(-N2[j]) - (-N2[i])*rhs[j])/D; s = (N1[i]*rhs[j]-rhs[i]*N1[j])/D
            return all(t*N1[k]-s*N2[k] == rhs[k] for k in range(4))
    return None  # parallel directions
def crit(L1, L2, sab=0):
    (u1,w1,a1,_),(u2,w2,a2,_) = L1, L2
    if sab == 0: return a1*a2*br(u1,u2) == br(w1,w2)
    if sab == 1: return a1*a2*br(u1,u2) == -br(w1,w2)
    return a1/a2*br(u1,u2) == br(w1,w2)
rng = random.Random(20261219)
agree = 0; total = 0; meets = 0; red1 = 0; red2 = 0; online = 0
for trial in range(3000):
    if trial % 2 == 0:   # engineered meeting pair: two lines through a common point g
        g = rand_sl2(rng); us = [(Fr(1), Fr(rng.randint(-5,5),rng.randint(1,3))) for _ in range(2)]
        L1, L2 = line_through(g, us[0]), line_through(g, us[1])
    else:                # random pair (generically skew)
        L1 = line_through(rand_sl2(rng), (Fr(1), Fr(rng.randint(-5,5),rng.randint(1,3))))
        L2 = line_through(rand_sl2(rng), (Fr(1), Fr(rng.randint(-5,5),rng.randint(1,3))))
    for L in (L1, L2):   # sanity: points of the line are in SL2
        u,w,a,g = L; t = Fr(rng.randint(-9,9),7); h = [[g[i][j] + t*u[i]*w[j] for j in range(2)] for i in range(2)]
        online += (det2(h[0][0],h[0][1],h[1][0],h[1][1]) == 1) and (mat_vec(h, perp(w)) == tuple(a*x for x in u))
    gm = meet_geom(L1, L2)
    if gm is None or br(L1[0],L2[0]) == 0 or br(L1[1],L2[1]) == 0: continue
    total += 1; meets += gm; agree += (gm == crit(L1,L2)); red1 += (gm == crit(L1,L2,1)); red2 += (gm == crit(L1,L2,2))
R['part1'] = dict(pairs=total, meeting=meets, agree=agree, red_sign_agree=red1, red_ratio_agree=red2, points_on_Z=online)
print('RESULT part1 criterion pairs=%d meeting=%d agree=%d fails=%d reds_agree=%d,%d (must be < pairs) on_Z=%d/6000' % (total, meets, agree, total-agree, red1, red2, online))
# ---------- Part 2: Lemma I counts. grid (i,j) in [0,N)^2, labels k in [M,2M] (alpha=k/M), M = N.
# incident iff |k k' (i'-i) - M^2 (j'-j)| <= M^2  (i.e. |alpha alpha' dx - dy| <= delta = 1/N)
def counts(K, N):
    M = N; I = np.arange(N); X, Y = np.meshgrid(I, I, indexing='ij'); X = X.ravel(); Y = Y.ravel(); Kf = K.ravel().astype(np.int64)
    tot = 0; W = 0.0
    for p in range(N*N):
        di = X - X[p]; dj = Y - Y[p]
        inc = np.abs(Kf[p]*Kf*di - M*M*dj) <= M*M
        inc[p] = False
        tot += int(inc.sum())
        dist = np.sqrt(di[inc]**2 + dj[inc]**2)/N
        W += float((1.0/np.maximum(dist, 1.0/N)).sum())
    d = 1.0/N
    return tot, tot*d**3, W*d**3
def local_search(N, K0, sweeps, rng):
    M = N; I = np.arange(N); X, Y = np.meshgrid(I, I, indexing='ij'); X = X.ravel(); Y = Y.ravel()
    K = K0.ravel().astype(np.int64).copy(); cand = np.arange(M, 2*M+1, dtype=np.int64)
    for sw in range(sweeps):
        order = list(range(N*N)); rng.shuffle(order)
        for p in order:
            di = X - X[p]; dj = Y - Y[p]
            inc = np.abs(cand[:,None]*K[None,:]*di[None,:] - M*M*dj[None,:]) <= M*M
            inc[:, p] = False
            c = inc.sum(axis=1); best = np.flatnonzero(c == c.max())
            K[p] = cand[best[rng.randrange(len(best))]]
    return K.reshape(N,N)
def fam(name, N, rng):
    M = N; I = np.arange(N); X, Y = np.meshgrid(I, I, indexing='ij')
    if name == 'const': return np.full((N,N), (3*M)//2)
    if name == 'lin_y': return M + (Y*M)//N
    if name == 'col_rand': return np.repeat(np.array([rng.randint(M,2*M) for _ in range(N)])[:,None], N, axis=1)
    if name == 'rand': return np.array([[rng.randint(M,2*M) for _ in range(N)] for _ in range(N)])
    if name == 'hairbrush':  # all lines meeting the line (x0,y0,alpha0) = (-1, -2, 1) when label in range
        x = X/N; y = Y/N; a = (y + 2.0)/(1.0*(x + 1.0)); k = np.rint(a*M).astype(int)
        return np.clip(k, M, 2*M)
    if name == 'mobius_bushes':  # labels making many triples meet: alpha^2 = local slope of y = c x^2 type pencils
        x = X/N; y = Y/N; a = np.sqrt(1.0 + 3.0*np.abs(np.sin(7*x + 3*y))); return np.clip(np.rint(a*M).astype(int), M, 2*M)
part2 = []
t0 = time.time()
for N in [8, 12, 16, 24, 32, 48, 64, 96]:
    row = dict(N=N)
    for name in ['const','lin_y','col_rand','rand','hairbrush','mobius_bushes']:
        if N >= 96 and name in ('col_rand','rand','mobius_bushes'): continue
        tot, In, Wn = counts(fam(name, N, rng), N); row[name] = [tot, round(In,4), round(Wn,4)]
    if N <= 32:
        best = None
        for start in ['const','rand','hairbrush','col_rand']:
            K = local_search(N, fam(start, N, rng), 6 if N <= 24 else 4, rng)
            tot, In, Wn = counts(K, N)
            if best is None or tot > best[0]: best = (tot, In, Wn, start, K)
        row['adversary'] = [best[0], round(best[1],4), round(best[2],4), best[3]]
        R.setdefault('adv_configs', {})[str(N)] = best[4].tolist()
    L = math.log(N); row['adv_over_log2'] = round(row.get('adversary',[0,0])[1]/L**2, 4) if 'adversary' in row else None
    part2.append(row); print('N=%d' % N, json.dumps(row), 't=%.0fs' % (time.time()-t0), flush=True)
R['part2'] = part2
json.dump(R, open(OUT,'w'))
# ---------- Part 3: SL2(F_q), q prime.
def fq_lines(q):
    P1 = [(1,x) for x in range(q)] + [(0,1)]
    pts = [(a,b,c,d) for a in range(q) for b in range(q) for c in range(q) for d in range(q) if (a*d-b*c) % q == 1]
    idx = {p:i for i,p in enumerate(pts)}
    lines = {}   # (u,w) -> list over alpha of frozenset of point indices
    for u in P1:
        for w in P1:
            wp = (-w[1] % q, w[0] % q); L = []
            for al in range(1,q):
                S = frozenset(i for i,(a,b,c,d) in enumerate(pts) if ((a*wp[0]+b*wp[1]) % q, (c*wp[0]+d*wp[1]) % q) == ((al*u[0]) % q, (al*u[1]) % q))
                L.append(S)
            lines[(u,w)] = L
    return pts, lines
def dvir(q): return math.comb(q+3,4) - math.comb(q+1,4)
part3 = []
for q in [int(a) for a in (sys.argv[2].split(',') if len(sys.argv) > 2 else ['2','3','5','7'])]:
    pts, lines = fq_lines(q); dirs = list(lines.keys())
    sizes = set(len(S) for L in lines.values() for S in L)
    row = dict(q=q, points=len(pts), directions=len(dirs), line_sizes=sorted(sizes), dvir_bound=dvir(q))
    # meeting criterion over F_q vs geometry (intersection of point sets)
    bad = 0; chk = 0
    for (d1,d2) in itertools.combinations(dirs, 2):
        (u1,w1),(u2,w2) = d1,d2
        for a1 in range(1,q):
            for a2 in range(1,q):
                inter = len(lines[d1][a1-1] & lines[d2][a2-1]); chk += 1
                c = (a1*a2*br(u1,u2) - br(w1,w2)) % q == 0 and br(u1,u2) % q != 0
                bad += (inter > 0) != c; bad += inter > 1
    row['criterion_checked'] = chk; row['criterion_fails'] = bad
    if q <= 3:
        best = None
        for choice in itertools.product(range(q-1), repeat=len(dirs)):
            U = set()
            for d,a in zip(dirs, choice): U |= lines[d][a]
            if best is None or len(U) < best[0]: best = (len(U), choice)
        row['exact_min_exhaustive'] = best[0]; row['argmin'] = list(best[1])
    else:
        from ortools.sat.python import cp_model
        m = cp_model.CpModel(); xv = {(d,a): m.NewBoolVar('') for d in dirs for a in range(q-1)}; yv = [m.NewBoolVar('') for _ in pts]
        for d in dirs:
            m.AddExactlyOne([xv[(d,a)] for a in range(q-1)])
            for a in range(q-1):
                for i in lines[d][a]: m.AddImplication(xv[(d,a)], yv[i])
        m.Minimize(sum(yv)); s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = 150; s.parameters.num_workers = 1
        st = s.Solve(m); row['cpsat'] = dict(status=s.StatusName(st), obj=int(s.ObjectiveValue()), bound=int(math.ceil(s.BestObjectiveBound()-1e-9)), t=round(s.WallTime(),1))
        row['argmin'] = [next(a for a in range(q-1) if s.Value(xv[(d,a)])) for d in dirs]
        from scipy.optimize import milp, LinearConstraint, Bounds   # second solver: HiGHS branch-and-cut via scipy
        from scipy.sparse import coo_matrix
        nx = len(dirs)*(q-1); ny = len(pts); rows=[]; cols=[]; vals=[]; lo=[]; hi=[]; r=0
        for di,d in enumerate(dirs):
            for a in range(q-1): rows.append(r); cols.append(di*(q-1)+a); vals.append(1.0)
            lo.append(1); hi.append(1); r+=1
            for a in range(q-1):
                for i in lines[d][a]:
                    rows += [r, r]; cols += [nx+i, di*(q-1)+a]; vals += [1.0, -1.0]; lo.append(0); hi.append(np.inf); r+=1
        A = coo_matrix((vals,(rows,cols)), shape=(r, nx+ny)).tocsr(); cost = np.r_[np.zeros(nx), np.ones(ny)]
        res = milp(cost, constraints=LinearConstraint(A, lo, hi), integrality=np.ones(nx+ny), bounds=Bounds(0,1), options=dict(time_limit=150))
        row['highs'] = dict(status=res.message[:60], obj=None if res.x is None else round(float(res.fun),3), bound=round(float(getattr(res,'mip_dual_bound',float('nan'))),3))
    # max meeting pairs (L^2 / Cordoba) over random local search, and Cordoba bound
    part3.append(row); R['part3'] = part3; json.dump(R, open(OUT,'w')); print('q=%d' % q, json.dumps({k:v for k,v in row.items() if k!='argmin'}), flush=True)
R['part3'] = part3
json.dump(R, open(OUT,'w'))
print('RESULT sk_a done t=%.0fs' % (time.time()-t0))
