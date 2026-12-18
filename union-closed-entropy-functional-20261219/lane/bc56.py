# UC-56 PROGRAM 1b: equal-frequency block cones  F = B |x G = (B - {t}) u {t u g : g in G}  (t = U_B, 0 in G, disjoint grounds).
# Closed form (Prop EB): W(F) = c^2 W(G) + kappa,  kappa = (2 q_1 - 1) H(T) - c (1 - c) ln g,  c = g/m, m = |B| - 1 + g,
# q_1 = (beta_1 - 1 + g)/m (beta_1 = common count of B), H(T) = ln m - c ln g;  L_1 = U_B, F|L_1 = B, F|(U - L_1) = G.
# Part S: scan B (equal-frequency union-closed, n_B <= 4) x G (union-closed, 0 in G, n_G <= 4, times Q_d, d <= 3) by the closed form
#         for TOPSPLIT failures  kappa + c^2 w_G < min(w_B, w_G).
# Part D: direct evaluation (lv54.W) of the main family B6 |x (B6' x Q_d) and the smallest scan killers: closed form vs direct,
#         TOPSPLIT, BOTSPLIT, ORCH (prefix splits), BLOCK (some level union), LEVEL (some single level), OW.
# usage: bc56.py  -> bc56.log lines KILL / DIRECT / RESULT; bc56.json (killers for program 2)
import sys, math, json, itertools
import os; HERE = os.path.dirname(os.path.abspath(__file__)) + '/'; sys.path.insert(0, HERE)
sys.path.insert(0, HERE + 'uc54'); sys.path.insert(0, HERE + 'uc47_20261218')
import lv54 as L54; import fac47 as Fm
W, levels_w = L54.W, L54.levels_w
def tr(F, S): return sorted({T & S for T in F})
def kappa(beta, beta1, g):
    m = beta - 1 + g; c = g / m; q1 = (beta1 - 1 + g) / m; HT = math.log(m) - c * math.log(g)
    return (2 * q1 - 1) * HT - c * (1 - c) * math.log(g), c, m
def prodQ(G, nG, d): return sorted({T | (e << nG) for T in G for e in range(1 << d)}), nG + d
def bcone(B, nB, G, nG):
    t = max(B); return sorted({b << nG for b in B if b != t} | {(t << nG) | g for g in G}), nB + nG
def allW(F, n):
    m = len(F); cnt, Lv = levels_w(F, [1] * m, n); lm = [x[1] for x in Lv]; Lc = len(lm); U = 0
    for T in F: U |= T
    WF = W(F, n); r = dict(WF=WF, L=Lc)
    if Lc < 2: return r
    WS = lambda S: W(tr(F, S), n)
    r['TOP'] = WF - min(WS(lm[0]), WS(U ^ lm[0])); r['BOT'] = WF - min(WS(lm[-1]), WS(U ^ lm[-1]))
    pre = [sum(lm[:i]) for i in range(1, Lc)]; r['ORCH'] = max(WF - min(WS(P), WS(U ^ P)) for P in pre)
    if Lc <= 10:
        blk = []
        for s in range(1, (1 << Lc) - 1):
            Z = sum(lm[i] for i in range(Lc) if s >> i & 1); blk.append((WF - WS(U ^ Z), s))
        r['BLOCK'], r['BLOCKarg'] = max(blk)
        r['ORALL'] = min(max(WF - WS(U ^ sum(lm[i] for i in range(Lc) if s >> i & 1)), WF - WS(sum(lm[i] for i in range(Lc) if s >> i & 1))) for s in range(1, (1 << Lc) - 1))
    r['LEVEL'] = max(WF - WS(U ^ Z) for Z in lm)
    return r
if __name__ == '__main__':
    print('START bc56', flush=True); fams = {n: [] for n in range(1, 5)}
    for n in range(1, 5): Fm.dfs_all(n, lambda mem, n=n: fams[n].append(sorted(mem)) if len(mem) >= 2 else None)
    EQB = []; GS = []
    for n in range(1, 5):
        for F in fams[n]:
            U = 0
            for T in F: U |= T
            if U != (1 << n) - 1: continue
            cnt, Lv = levels_w(F, [1] * len(F), n)
            if len(Lv) == 1: EQB.append((F, n, Lv[0][0], W(F, n)))
            if 0 in F:
                for d in range(0, 4): G, nG = prodQ(F, n, d); GS.append((G, nG, d, W(G, nG)))
    print('scan: EQ bases', len(EQB), 'max w_B', max(e[3] for e in EQB), 'G list', len(GS), flush=True)
    kills = []
    for B, nB, b1, wB in EQB:
        if wB <= 0.5: continue
        for G, nG, d, wG in GS:
            k, c, m = kappa(len(B), b1, len(G)); s = k + c * c * wG - min(wB, wG)
            if s < -1e-9: kills.append((m, nB + nG, s, B, nB, G, nG, d))
    kills.sort(key=lambda x: (x[0], x[1], x[2])); print('RESULT scan kills', len(kills), flush=True)
    for x in kills[:8]: print('KILL m=%d n=%d slack=%.12f B=%s nB=%d G=%s nG=%d d=%d' % x, flush=True)
    B6 = [0, 7, 11, 13, 14, 15]; out = dict(kills=[list(x) for x in kills[:40]], direct=[])
    cases = [('B6xB6Q%d' % d, B6, 4) + prodQ(B6, 4, d) for d in range(0, 7)] + [('scan%d' % i, x[3], x[4], x[5], x[6]) for i, x in enumerate(kills[:5])]
    for name, B, nB, G, nG in cases:
        F, n = bcone(B, nB, G, nG); cnt, Lv = levels_w(B, [1] * len(B), nB)
        k, c, m = kappa(len(B), Lv[0][0], len(G)); cf = k + c * c * W(G, nG); r = allW(F, n)
        print('DIRECT', name, 'm=%d n=%d W(F)=%.12f closed=%.12f W(B)=%.12f W(G)=%.12f' % (len(F), n, r['WF'], cf, W(B, nB), W(G, nG)),
              ' '.join('%s=%.6g' % (k_, v) for k_, v in r.items() if k_ not in ('WF',)), flush=True)
        out['direct'].append(dict(name=name, F=F, n=n, B=B, nB=nB, G=G, nG=nG, **{k_: v for k_, v in r.items()}))
    json.dump(out, open(HERE + 'uc56/bc56.json', 'w')); print('RESULT bc56 done', flush=True)
