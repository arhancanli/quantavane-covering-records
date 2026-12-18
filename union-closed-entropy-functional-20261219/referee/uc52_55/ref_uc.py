# Referee checks for UC-52..55 (identities, closed forms, witnesses, n<=4 banks). Own code; imports only ucw.py.
import sys, os, math, random, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ucw import *
from mpmath import mp, mpf, log as mlog
random.seed(1219)
P = print
def H_of(F, S): return Hm({T: 1 for T in F}, S, len(F))
def S_sets(F):
    lv, cnt = levels({T: 1 for T in F}); out = []; S = 0
    for q, L in lv: S |= L; out.append((q, L, S))
    return out
# ---------- Theorem ID, Corollary L, Theorem PI, Lemma AB, Corollary HS ----------
def check_ID(F, Z):
    m = len(F); U = union(F); X = U & ~Z
    ch = S_sets(F); nu = push(F, X)
    T1 = 0.0
    for j, (q, L, S) in enumerate(ch):
        qn = ch[j + 1][0] if j + 1 < len(ch) else 0
        T1 += (qn and (q - qn) or q) / m * (H_of(F, S) - H_of(F, S & ~Z))
    Hc = LN(m) - Hm(nu, X, m)
    return abs(W(F) - (Wmu(nu) + 2 * T1 - Hc))
def check_L(F, i):
    m = len(F); U = union(F); ch = S_sets(F); q_i, Z, _ = ch[i]; X = U & ~Z
    nu = push(F, X); G = list(nu.keys()); M = Wmu(nu) - W(G); Hc = LN(m) - Hm(nu, X, m)
    MI = 0.0
    for j in range(i, len(ch)):
        q, L, S = ch[j]; qn = ch[j + 1][0] if j + 1 < len(ch) else 0
        V = S & ~Z; Y = X & ~S
        I = H_of(F, Z | V) + H_of(F, Y | V) - H_of(F, Z | Y | V) - H_of(F, V)
        MI += (q - qn) / m * I
    margin = W(F) - W(G)
    return abs(margin - ((2 * q_i / m - 1) * Hc + 2 * MI + M)), margin
def check_PI(F, Z):
    m = len(F); U = union(F); X = U & ~Z; ch = S_sets(F)
    nu = push(F, X); mu = push(F, Z)
    IXZ = H_of(F, X) + H_of(F, Z) - LN(m)
    s = 0.0; ab = 0.0; Iprev = 0.0
    for j, (q, L, S) in enumerate(ch):
        qn = ch[j + 1][0] if j + 1 < len(ch) else 0
        Ij = H_of(F, S & X) + H_of(F, S & Z) - H_of(F, S)
        s += (q - qn) / m * Ij; ab += (1 - 2 * q / m) * (Ij - Iprev); Iprev = Ij
    Delta = IXZ - 2 * s
    r1 = abs(W(F) - (Wmu(nu) + Wmu(mu) + Delta)); r2 = abs(Delta - ab)
    return r1, r2, W(F) - Wmu(nu) - Wmu(mu)
def closure(gens):
    F = set(gens)
    while True:
        new = {a | b for a in F for b in F} - F
        if not new: return sorted(F)
        F |= new
uc = {n: uc_with_empty(n) for n in range(1, 5)}
P("UCcounts_with_empty", [len(uc[n]) for n in range(1, 5)], "(expect 2 7 61 2480)")
allfam = []
for n in range(1, 5):
    for fm in uc[n]:
        F = fam_list(fm)
        if union(F) == (1 << n) - 1:   # full support on [n]
            allfam.append(F)
            if len(F) > 1: allfam.append([T for T in F if T])
P("labelled full-support UC families n<=4:", len(allfam))
mx = [0, 0, 0, 0]; hsmin = 1e9; nfam = 0
bank = [F for F in allfam if len(F) >= 2]
for _ in range(400):
    n = random.randint(5, 7); gens = [random.randrange(1, 1 << n) for _ in range(random.randint(2, 6))]
    if random.random() < .5: gens.append(0)
    bank.append(closure(gens))
nonuc = [sorted(set(random.sample(range(16), random.randint(3, 9)))) for _ in range(300)]
for F in bank + nonuc:
    U = union(F); pts = list(bits(U)); nfam += 1
    subs = [sum(1 << p for p in c) for r in range(1, len(pts)) for c in itertools.combinations(pts, r)]
    if len(subs) > 40: subs = random.sample(subs, 40)
    for Z in subs:
        mx[0] = max(mx[0], check_ID(F, Z)); r1, r2, sup = check_PI(F, Z); mx[1] = max(mx[1], r1); mx[2] = max(mx[2], r2)
    ch = S_sets(F)
    if len(ch) >= 2:
        for i in range(len(ch)): mx[3] = max(mx[3], check_L(F, i)[0])
    m = len(F); Zh = sum(1 << x for x in pts if 2 * sum(1 for T in F if T >> x & 1) > m)
    if 0 < Zh < U and F in bank:
        r1, r2, sup = check_PI(F, Zh); hsmin = min(hsmin, sup)
P("RESULT identities: families %d  max|ID| %.2e  max|PI| %.2e  max|AB| %.2e  max|CorL| %.2e  HS min(W-Wnu-Wmu) %.3e (must be >= 0)" % (nfam, *mx, hsmin))
# ---------- n<=4 bank: OW, LEVEL-DL, BLOCK-DL, TOP/BOT, TOPSPLIT ----------
ow = lev = blk = top = bot = tsp = nml = 0
for F in allfam:
    if len(F) < 2: continue
    w = W(F); U = union(F)
    if w < -1e-12: ow += 1
    ch = S_sets(F)
    if len(ch) < 2: continue
    nml += 1
    mg = [w - W(trace(F, U & ~L)) for q, L, S in ch]
    if max(mg) < -1e-12: lev += 1
    if mg[0] < -1e-12: top += 1
    if mg[-1] < -1e-12: bot += 1
    Ls = [L for q, L, S in ch]; best = -9
    for r in range(1, len(Ls)):
        for c in itertools.combinations(Ls, r):
            Z = sum(c); best = max(best, w - W(trace(F, U & ~Z)))
    if best < -1e-12: blk += 1
    L1 = Ls[0]
    if w < min(W(trace(F, L1)), W(trace(F, U & ~L1))) - 1e-12: tsp += 1
P("RESULT n<=4 bank (full support, %d multi-level): OW fails %d, LEVEL-DL fails %d, BLOCK-DL fails %d, TOPSPLIT fails %d, TOP-only fails %d, BOT-only fails %d" % (nml, ow, lev, blk, tsp, top, bot))
# ---------- named witnesses ----------
def fs(*ss): return sorted(sum(1 << int(ch) for ch in s) for s in ss)
E = ''
def margins(F):
    U = union(F); w = W(F); return [w - W(trace(F, U & ~L)) for q, L, S in S_sets(F)]
F3 = fs(E, '0', '01')
h13 = math.log(3) - 2 / 3 * math.log(2)
P("F3: W %.13f  closed (1/3)(ln3-(4/3)ln2) %.13f  margins %s" % (W(F3), (math.log(3) - 4 / 3 * math.log(2)) / 3, margins(F3)))
P("F3 CorL top:", check_L(F3, 0), " M_top should be -(1/3)h(1/3) =", -h13 / 3, " got", Wmu(push(F3, 2)) - W(trace(F3, 2)))
P("TOP witness {e,0,012,013,0123} margins", margins(fs(E, '0', '012', '013', '0123')), "(claim -0.0227859696877, 0.179947246278, 0.200242919981)")
P("BOT witness {0,1,01,012} margins", margins(fs('0', '1', '01', '012')), "(claim bottom -0.0196305059427, top 0.34657359028)")
P("HALF witness margins", margins(fs(E, '0', '1', '01', '0123', '0124', '01234')), "(claim -0.0343975800597, 0.0918098195296, 0.146689507542)")
nu = fs(E, '0', '01', '1', '2'); P("RED non-UC {e,0,01,1,2} best level margin", max(margins(nu)), "(claim -0.432791131376)")
Fo = fs('13', '05', '0135', '01235', '012345'); U = union(Fo); w = W(Fo); sl = 9
for r in range(1, 6):
    for c in itertools.combinations(range(6), r):
        Z = sum(1 << x for x in c); sl = min(sl, w - min(W(trace(Fo, Z)), W(trace(Fo, U & ~Z))))
P("ORARB killer W %.11f slack %.13f (claim 0.32742530001, -0.0191482902698)" % (w, sl))
# ---------- Prop PK ----------
for d in range(1, 9):
    a, b = 1 << d, 1 << (d + 1); cube = 3 << d
    F = sorted({a, b} | {a | b | (T << 0) for T in range(0)} | {(a | b) | T for T in range(1 << d)})
    w = W(F); g = 2 ** d; cf = g / (g + 2) * math.log(1 + 2 ** (1 - d))
    wab = W(trace(F, a | b)); wq = W(trace(F, (1 << d) - 1))
    P("PK d=%d m=%d W %.15f closed %.15f |diff| %.1e  W(ab) %.12f (ln3/3 %.12f) W(cube) %.1e  pair 2W-W(ab)-W(cube) %.14f" % (d, len(F), w, cf, abs(w - cf), wab, math.log(3) / 3, wq, 2 * w - wab - wq))
mp.dps = 40
d = 3; g = mpf(8); m = g + 2; WF = g / m * mlog(m / g); P("PK d=3 pair value at 40 digits:", 2 * WF - mlog(3) / 3)
# ---------- Prop KB ----------
def A_(g): return (g - 1) * mlog(1 + 1 / g) - mlog(g) / (g + 1)
def B_(g): return A_(g) - (2 * (g + 1) / (g + 2)) * A_(g / 2)
for d in range(1, 11):
    F = [0] + [1 | (T << 1) for T in range(1 << d)]; m = len(F); w = W(F); U = union(F)
    da = m * (w - W(trace(F, U & ~1))); db = m * (w - W(trace(F, U & ~2)))
    mp.dps = 30; g = mpf(2) ** d
    P("KB d=%2d m*Delta apex %.12f A(g) %.12f | base %.12f B(g) %.12f" % (d, da, float(A_(g)), db, float(B_(g))))
for k in (0, 1, 2, 4, 8):
    first = None
    for d in range(1, 400):
        mp.dps = 80 + d; g = mpf(2) ** d
        if 2 ** k * A_(g) + d * B_(g) < 0: first = d; break
    P("KB phi=p^%d first failure d = %s" % (k, first))
mp.dps = 50
for gg in (32, 64, 1024, 2 ** 20):
    g = mpf(gg); P("KB bound check g=%d B(g)=%.6f  rhs bound %.6f" % (gg, float(B_(g)), float(1 - (2 * (g + 1) / (g + 2)) * (1 - 3 / g - 2 * mlog(g / 2) / (g + 2)))))
# ---------- Lemma TW (twin blow-up invariance, general F) ----------
mt = 0
for F in random.sample(bank, 300):
    U = union(F); x = random.choice(list(bits(U))); nb = U.bit_length()
    G = [T | ((T >> x & 1) << nb) for T in F]; mt = max(mt, abs(W(F) - W(G)))
P("RESULT TW twin blow-up max|W diff| %.2e over 300 families" % mt)
# ---------- EQ-NT example ----------
Fe = fs(E, '123', '0123', '04', '0124', '0134', '0234', '1234', '01234')
print("EQ-NT: union-closed", closure(Fe) == Fe, "m", len(Fe), "counts", [sum(1 for T in Fe if T >> x & 1) for x in range(5)],
      "2-members", [T for T in Fe if bin(T).count('1') == 2])
perm_ok = [p for p in itertools.permutations(range(5)) if sorted(sum(1 << p[x] for x in bits(T)) for T in Fe) == Fe]
P("EQ-NT automorphisms", len(perm_ok), "orbit of 0:", sorted({p[0] for p in perm_ok}))
