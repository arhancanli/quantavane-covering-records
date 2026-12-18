# (1) program-1 check of the SPLIT counterexample D(6,3); (2) the explicit DL sufficient condition (claim Lemma 3):
#   LB(x) = 2(N/m)[<w', p_D - p'> + g_d^L(p) - g_u^L(p) + 2 p_x ln2] - ln(1 + N/m')  (<= DL margin);  LB := 0 if N = 0 (Lemma E)
#   test: does every family have an x with LB(x) >= 0 ?  (n <= 4 all families, n = 5 iso representatives)
import sys, math, itertools; sys.path.insert(0, __file__.rsplit('/', 1)[0]); import fac47 as Fm
def lov(G, wts, pt, n):          # Lovasz extension at point pt of S -> H(law on G with weights wts restricted to S); also greedy vertex
    tot = sum(wts); order = sorted(range(n), key=lambda y: -pt[y]); T = 0; prev = 0.0; val = 0.0; w = [0.0] * n
    for i, y in enumerate(order):
        T |= 1 << y; d = {}
        for S, c in zip(G, wts): d[S & T] = d.get(S & T, 0) + c
        H = -sum(c / tot * math.log(c / tot) for c in d.values()); w[y] = H - prev; prev = H
    return sum(w[y] * pt[y] for y in range(n)), w
def suff(F, n):
    m = len(F); best = -9
    for x in range(n):
        b = 1 << x; Fp = sorted({S & ~b for S in F}); mp = len(Fp); N = m - mp
        if N == 0: return 0.0
        Fs = set(F); Dd = [T for T in Fp if T in Fs and (T | b) in Fs]
        p = [sum(1 for S in F if S >> y & 1) / m if y != x else 0.0 for y in range(n)]
        pp = [sum(1 for S in Fp if S >> y & 1) / mp if y != x else 0.0 for y in range(n)]
        pD = [sum(1 for S in Dd if S >> y & 1) / N if y != x else 0.0 for y in range(n)]
        _, w1 = lov(Fp, [1] * mp, pp, n); gu_p, _ = lov(Fp, [1] * mp, p, n); gd_p, _ = lov(Dd, [1] * N, p, n)
        px = sum(1 for S in F if S & b) / m
        br = sum(w1[y] * (pD[y] - pp[y]) for y in range(n)) + gd_p - gu_p + 2 * px * math.log(2)
        best = max(best, 2 * N / m * br - math.log(1 + N / mp))
    return best
c = {'fams': 0, 'fail': 0}; worst = [1]
def vis(F, n):
    if len(F) < 2: return
    c['fams'] += 1; s = suff(F, n)
    if s < -1e-12: c['fail'] += 1; worst[0] = min(worst[0], s / math.log(len(F)))
for n in range(1, 5): Fm.dfs_all(n, lambda mem: vis(sorted(mem), n))
print('n<=4', c, 'worst', worst[0], flush=True)
PM = [[sum(1 << pi[i] for i in range(5) if S >> i & 1) for S in range(32)] for pi in itertools.permutations(range(5))]
def v5(mem):
    F = tuple(sorted(mem))
    if len(F) < 2 or any(tuple(sorted(pm[S] for S in F)) < F for pm in PM): return
    vis(list(F), 5)
Fm.dfs_all(5, v5); print('RESULT suffdl n<=5(iso)', c, 'worst', worst[0], flush=True)
X = [512, 256, 128]; Xm = sum(X); full = 63
Dfam = sorted({0, 256, 256 | 128, Xm} | {Xm | full} | {Xm | (full & ~(1 << i)) for i in range(6)})
Dfam = sorted({0, 256, 256 | 512, 256 | 512 | 128} | {Xm | full} | {Xm | (full & ~(1 << i)) for i in range(6)})
o = Fm.evaluate(Dfam, 10); print('prog1 D(6,3) m', len(Dfam), 'SPLIT-EXIST W-margin', o[4, 0, 1, 0] * 2 * math.log(len(Dfam)), 'DL-EXIST', o[4, 0, 2, 0] * 2 * math.log(len(Dfam)), 'OW W', o[4, 0, 0, 0] * 2 * math.log(len(Dfam)))
