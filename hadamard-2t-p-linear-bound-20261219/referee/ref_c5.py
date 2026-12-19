# Fresh-referee program for C-5 (written independently of code/c5_*.py).
# Modes: own2 BMAX | own1 BMAX | theirs CERT | lemma
# own*: warm-started weighted LLL (pure Python, floats) -> rigorous arb (python-flint ball arithmetic) level data
# theirs: re-derive det/Y/E/drop of every certificate line with arb, compare with stored Yceil/delta, then constants.
import sys, json, math, random, time
from fractions import Fraction as F
from flint import arb, ctx
import mpmath as mp

def fr(x):  # exact Fraction of an exact arb (radius 0)
    m, e = x.man_exp(); m, e = int(m), int(e)
    return F(m) * (F(2)**e if e >= 0 else F(1, 2**(-e)))
def lo(x): return fr(x.mid()) - fr(x.rad())
def hi(x): return fr(x.mid()) + fr(x.rad())
def fl(x): return float(x.mid())
def ceilF(q): return -((-q.numerator) // q.denominator)

def consts(levels, Y0tag=""):
    # levels: list of (Yceil:int, dlo:Fraction). Envelope, monotone step bound B(u), C(w0), D(c).
    levels = sorted(levels)
    segs = []; best = F(0)
    for Y, d in levels:
        if d > best: best = d
        if segs and segs[-1][0] == Y: segs[-1] = (Y, best)
        elif not segs or best > segs[-1][1]: segs.append((Y, best))
    Y0 = segs[0][0]
    A = []; acc = Y0     # steps with f < Y0: floor(f) <= Y0-1 drops by >= 1 per power-of-2 step -> <= Y0 steps
    for j, (Y, d) in enumerate(segs):
        A.append(acc)
        if j + 1 < len(segs): acc += ceilF(F(segs[j+1][0] - Y) / d)
    mp.mp.prec = 120
    lg = lambda x: mp.log(x, 2)
    mp.mp.prec = 64
    LS = [lg(mp.mpf(Y)) for Y, d in segs]
    def Csup(w0, K=32):
        lo_u = mp.mpf(2)**w0; rows = []; Lb = mp.mpf(0); coarse = mp.mpf(0)
        for j, (Y, d) in enumerate(segs):
            if j + 1 == len(segs): break
            h = mp.mpf(segs[j+1][0])
            if h <= lo_u: continue
            a = max(mp.mpf(Y), lo_u)
            al = 2*A[j] + 4 - F(2*Y) / d; al = mp.mpf(al.numerator) / al.denominator
            be = mp.mpf(2) / (mp.mpf(d.numerator) / d.denominator)
            g = lambda x: al*lg(x)/x + be*lg(x)
            Lb = max(Lb, g(a), g(h))
            cb = (al*lg(a)/a if al >= 0 else al*lg(h)/h) + be*lg(h)
            coarse = max(coarse, cb); rows.append((cb, a, h, al, be))
        worst = Lb
        for cb, a, h, al, be in rows:
            if cb <= worst: continue
            r = (h / a) ** (mp.mpf(1) / K); x = a
            for i in range(K):
                x2 = h if i == K - 1 else x * r
                v = (al*lg(x)/x if al >= 0 else al*lg(x2)/x2) + be*lg(x2)
                worst = max(worst, v); x = x2
        return worst, coarse
    def Dc(c):
        c = F(c); worst = F(2*Y0 + 2)
        for j, (Y, d) in enumerate(segs):
            worst = max(worst, 2*(A[j] + 1) + 2 - c*Y)
            if j + 1 < len(segs):
                h = segs[j+1][0]
                worst = max(worst, 2*A[j] + 4 + 2*F(h - Y)/d - c*h)
        return ceilF(worst), F(2)/segs[-1][1] <= c
    out = ["%s segs=%d Y0=%d log2Ytop=%.3f dtop=%.3f" % (Y0tag, len(segs), Y0, float(lg(segs[-1][0])), float(segs[-1][1]))]
    for w0 in [16, 20, 24, 32, 64, 128, 256, 1024, 2048, 3000]:
        if mp.mpf(2)**w0 < segs[-1][0]:
            s, c = Csup(w0); out.append("C(w0=%d) fine=%.5f coarse=%.5f" % (w0, float(s), float(c)))
    for c in ["0.15", "0.1435", "0.10", "0.0934", "0.05", "0.01", "0.001"]:
        D, ok = Dc(c); out.append("c=%s D=%s tail_ok=%s" % (c, D if D < 10**9 else mp.nstr(mp.mpf(D), 7), ok))
    return out

def rig(rows, TH, PH, n):
    if n == 2:
        (a1,a2,a3),(b1,b2,b3),(c1,c2,c3) = rows
        det = a1*(b2*c3-b3*c2) - a2*(b1*c3-b3*c1) + a3*(b1*c2-b2*c1)
        Bt = sum(abs(r[0]) for r in rows); Ct = sum(abs(r[1]) for r in rows)
        E = sum((abs(arb(r[0])*TH + arb(r[1])*PH + arb(r[2])) for r in rows), arb(0))
        Y = arb(Bt)*TH + arb(Ct)*PH
    else:
        (a1,a2),(b1,b2) = rows; det = a1*b2 - a2*b1
        Bt = sum(abs(r[0]) for r in rows)
        E = sum((abs(arb(r[0])*TH + arb(r[1])) for r in rows), arb(0))
        Y = arb(Bt)*TH
    d = -(1 - (-(E*arb(2).log())).exp()).log() / arb(2).log()
    if not (E.is_finite() and d.is_finite()):
        print("NONFINITE", rows, E, d, flush=True); return det, 0, F(0), F(10), F(0)
    Eh = hi(E)
    dlo = F(math.floor(lo(d) * 2**40) - 1, 2**40)
    return det, ceilF(hi(Y)), dlo, Eh, lo(d)

def own(n, BMAX):
    ctx.prec = (3 if n == 2 else 2)*int(BMAX) + 600
    TH = arb(10).log()/arb(2).log(); PH = arb(26).log()/arb(2).log()
    if n == 2: vecs = [[1,0,-3],[0,1,-5],[0,0,1]]
    else: vecs = [[1,-3],[0,1]]
    def ev(v): return (arb(v[0])*TH + arb(v[1])*PH + arb(v[2])) if n == 2 else (arb(v[0])*TH + arb(v[1]))
    betas = [i/8 for i in range(8, 8*64+1)] + [i/4 for i in range(4*64+1, 4*512+1)] + [i/2 for i in range(2*512+1, int(2*BMAX)+1)]
    betas = [b for b in betas if b <= BMAX]
    levels = []; t0 = time.time(); bad = 0
    for beta in betas:
        T = 2.0**beta if beta < 1000 else None
        sc = arb(2)**arb(beta)
        def wf(v, e):
            if n == 2: return [fl(arb(v[0])/sc), fl(arb(v[1])/sc), fl(e*sc*sc)]
            return [fl(arb(v[0])/sc), fl(e*sc)]
        es = [ev(v) for v in vecs]
        N = len(vecs); dot = lambda x, y: sum(p*q for p, q in zip(x, y))
        def gs():
            ws = [wf(vecs[i], es[i]) for i in range(N)]; bs = []; mu = [[0.0]*N for _ in range(N)]
            for i in range(N):
                v = list(ws[i])
                for j in range(i):
                    mu[i][j] = dot(ws[i], bs[j]) / dot(bs[j], bs[j]); v = [p - mu[i][j]*q for p, q in zip(v, bs[j])]
                bs.append(v)
            return bs, mu
        k = 1; it = 0
        while k < N and it < 5000:
            it += 1
            for j in range(k-1, -1, -1):
                bs, mu = gs(); q = int(round(mu[k][j]))
                if q:
                    vecs[k] = [p - q*r for p, r in zip(vecs[k], vecs[j])]; es[k] = es[k] - q*es[j]
            bs, mu = gs()
            if dot(bs[k], bs[k]) >= (0.99 - mu[k][k-1]**2) * dot(bs[k-1], bs[k-1]): k += 1
            else:
                vecs[k], vecs[k-1] = vecs[k-1], vecs[k]; es[k], es[k-1] = es[k-1], es[k]; k = max(k-1, 1)
        det, Yc, dlo, Eh, _ = rig([tuple(v) for v in vecs], TH, PH, n)
        if abs(det) != 1 or Eh >= 1 or it >= 5000: bad += 1; continue
        levels.append((Yc, dlo, beta, [list(v) for v in vecs]))
    return levels, bad, time.time() - t0

def theirs(path, BMAX=3320):
    ctx.prec = 3*BMAX + 600
    TH = arb(10).log()/arb(2).log(); PH = arb(26).log()/arb(2).log()
    lv = []; bad = 0; nl = 0; worst_margin = None
    for line in open(path):
        dct = json.loads(line); nl += 1
        rows = [tuple(int(x) for x in r) for r in dct['rows']]
        det, Yc, dlo, Eh, dexact = rig(rows, TH, PH, 2)
        sY = int(dct['Yceil']); sd = F(dct['delta_num'], dct['delta_den'])
        ok = abs(det) == 1 and Eh < 1 and Yc <= sY and sd <= dexact
        if not ok: bad += 1
        lv.append((sY, sd))
    return lv, nl, bad

def lemma_test(levels, n=2, trials=25):
    # exact sanity test of the covering lemma at small levels: build the term, check s <= r and log2(r/s) <= E
    mp.mp.prec = 400; TH = mp.log(10, 2); PH = mp.log(26, 2); viol = 0; cnt = 0; rnd = random.Random(19)
    for Yc, dlo, beta, vecs in levels:
        if beta > 9: break
        V = [[mp.mpf(v[0]), mp.mpf(v[1]), v[0]*TH + v[1]*PH + v[2]] for v in vecs]
        E = sum(abs(v[2]) for v in V)
        for _ in range(trials):
            r = rnd.randrange(2**Yc, 2**(Yc + rnd.randrange(1, 60)))
            f = mp.log(r, 2); x = f - mp.floor(f)
            z = [sum(max(0, v[0]) for v in vecs), sum(max(0, v[1]) for v in vecs), x + sum(min(0, w[2]) for w in V)]
            M = mp.matrix([[V[i][k] for i in range(3)] for k in range(3)])
            t = mp.lu_solve(M, mp.matrix(z))
            fl_ = [int(mp.floor(t[i])) for i in range(3)]
            b = sum(fl_[i]*vecs[i][0] for i in range(3)); c = sum(fl_[i]*vecs[i][1] for i in range(3))
            a = int(mp.floor(f - b*TH - c*PH)); cnt += 1
            if b < 0 or c < 0 or a < 0: viol += 1; continue
            s = 2**a * 10**b * 26**c
            if s > r or mp.log(mp.mpf(r)/s, 2) > E + mp.mpf(10)**-60 or -mp.log(1 - mp.mpf(2)**-E, 2) < dlo: viol += 1
    return cnt, viol

if __name__ == "__main__":
    mode = sys.argv[1]
    print("START", mode, time.strftime("%H:%M:%S"), flush=True)
    if mode in ("own2", "own1"):
        n = 2 if mode == "own2" else 1; B = int(sys.argv[2])
        levels, bad, secs = own(n, B)
        print("levels", len(levels), "rejected", bad, "secs %.1f" % secs)
        if n == 2:
            cnt, viol = lemma_test(levels); print("lemma_test trials", cnt, "violations", viol)
        with open(sys.argv[3], "w") as f:
            for Yc, d, beta, vecs in levels: f.write(json.dumps({"beta": beta, "rows": vecs, "Yceil": Yc, "dlo": [d.numerator, d.denominator]}) + "\n")
        for l in consts([(Yc, d) for Yc, d, _, _ in levels], mode): print(l)
    elif mode == "theirs":
        lv, nl, bad = theirs(sys.argv[2])
        print("their lines", nl, "failing arb re-derivation", bad)
        for l in consts(lv, "theirs"): print(l)
    print("RESULT", mode, "done", time.strftime("%H:%M:%S"))
