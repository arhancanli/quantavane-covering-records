# Referee's own adversary against the UC-52 DO3 mix (dbl52 round 3 theta*): own W, own moves. 19 Dec 2026.
import sys, os, random, time, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ucw import W, union, bits
TH = {'p^4': .017, '1/N': .789, 'LEVpt/N': .041, 'LEVpt*N^-1/2': .019, 'N/m': .134}
def closure(G):
    F = set(G)
    while True:
        new = {a | b for a in F for b in F} - F
        if not new: return sorted(F)
        F |= new
def score(F):
    m = len(F); U = union(F); pts = list(bits(U)); WF = W(F)
    cnt = {x: sum(1 for T in F if T >> x & 1) for x in pts}
    lv = sorted(set(cnt.values()), reverse=True); nxt = {c: (lv[i + 1] if i + 1 < len(lv) else 0) for i, c in enumerate(lv)}
    D = {}; N = {}
    for x in pts:
        Fx = sorted({T & ~(1 << x) for T in F}); N[x] = m - len(Fx)
        if N[x] == 0: return None
        D[x] = WF - W(Fx)
    feats = {'p^4': {x: (cnt[x] / m) ** 4 for x in pts}, '1/N': {x: 1 / N[x] for x in pts},
             'LEVpt/N': {x: (cnt[x] - nxt[cnt[x]]) / m / N[x] for x in pts}, 'LEVpt*N^-1/2': {x: (cnt[x] - nxt[cnt[x]]) / m / math.sqrt(N[x]) for x in pts},
             'N/m': {x: N[x] / m for x in pts}}
    tot = 0.0
    for k, th in TH.items():
        g = feats[k]; s = sum(g.values()); tot += th * m * sum(g[x] * D[x] for x in pts) / s
    return tot
def cone(F, n): return [0] + [T << 1 | 1 for T in F], n + 1
rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 5); t0 = time.time(); best = (9, None); evals = 0
def rand_start():
    n = rng.randint(4, 8); G = [rng.randrange(1, 1 << n) for _ in range(rng.randint(2, 6))] + ([0] if rng.random() < .7 else [])
    F = closure(G)
    for _ in range(rng.randint(0, 3)):
        if len(F) < 120: F, n = cone(F, n)
    return F
while time.time() - t0 < float(sys.argv[1]):
    F = rand_start(); s = score(F); evals += 1
    for it in range(60):
        n = union(F).bit_length(); mv = rng.random()
        if mv < .45: G = closure(F + [rng.randrange(1, 1 << max(n, 1))])
        elif mv < .75 and len(F) > 3:
            r = rng.choice(F); G = closure([T for T in F if T != r])
        elif mv < .9 and len(F) < 150: G = cone(F, n)[0]
        else: G = closure(F + [rng.randrange(1, 1 << (n + 1))])
        if len(G) > 200 or len(G) < 3: continue
        sg = score(G); evals += 1
        if sg is not None and (s is None or sg < s): F, s = G, sg
    if s is not None and s < best[0]: best = (s, F); print("best %.6f m=%d n=%d %.0fs" % (s, len(F), union(F).bit_length(), time.time() - t0), flush=True)
print("RESULT do3_adv evals %d best %.6f m=%d family %s" % (evals, best[0], len(best[1]), best[1]), flush=True)
