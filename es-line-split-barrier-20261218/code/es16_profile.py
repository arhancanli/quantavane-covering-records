#!/usr/bin/env python3
"""ES-16 PROGRAM A (18 Dec 2026): profile-based split rules for SPLIT2/HALF.
Profile of p in an x-sorted signotope s (s(abc)=+1 : b below chord ac, i.e. a cup turn):
  cL = longest cup ending at p, kL = longest cap ending at p, cR = longest cup starting at p, kR = longest cap starting at p.
Convex k-set (program A definition): every middle point b of X is below ALL chords ac (a<b<c in X) or above all of them.
Bank: ALL pentagon-free signotopes on N = 5..8 (n = 5), random hexagon-free signotopes N = 9..12 (n = 6, SAT with random
phases), beds runs/constructions/etv_* (n = first index) and ce16 (n = 6).
Tests per set (S, n):  PS = exists 2-colouring constant on full-profile classes with no monochromatic (n-1)-gon;
                       PH = exists union of full-profile classes, (n-1)-gon-free, size >= |S|/2;
                       mono = some (n-1)-gon lies inside ONE full-profile class.
Universal SAT per profile type T (a single f: T-values -> {0,1} for every set with the same n).
Linear forms in the profile are special cases of the universal SAT (and are enumerated by es16_factory.py).   Writes es16_bank_n*.json (certificates)."""
import os, sys, itertools, json, random, time
from pysat.solvers import Solver
D = os.path.dirname(os.path.abspath(__file__)) + "/.."; OUT = D + "/runs/es16_20261218"; random.seed(16); t0 = time.time()
def sig_from_pts(P):
    P = sorted(P); N = len(P)
    return N, {(i, j, k): (1 if (P[j][0]-P[i][0])*(P[k][1]-P[i][1]) - (P[j][1]-P[i][1])*(P[k][0]-P[i][0]) > 0 else -1)
               for i, j, k in itertools.combinations(range(N), 3)}
def convex(s, X):
    for j in range(1, len(X) - 1):
        b = X[j]; v = {s[(a, b, c)] for a in X[:j] for c in X[j+1:]}
        if len(v) > 1: return False
    return True
def gons(N, s, k):
    # extend convex prefixes only (a subset of a convex set is convex)
    out = []
    def rec(X):
        if len(X) == k: out.append(X); return
        for q in range(X[-1] + 1 if X else 0, N - (k - len(X)) + 1):
            Y = X + [q]
            if len(Y) < 3 or convex(s, Y): rec(Y)
    rec([]); return [tuple(g) for g in out]
def profile(N, s):
    cupE = {}; capE = {}; cupS = {}; capS = {}
    for b in range(N):
        for a in range(b):
            cupE[a, b] = max([2] + [cupE[x, a] + 1 for x in range(a) if s[(x, a, b)] > 0])
            capE[a, b] = max([2] + [capE[x, a] + 1 for x in range(a) if s[(x, a, b)] < 0])
    for a in range(N - 1, -1, -1):
        for b in range(N - 1, a, -1):
            cupS[a, b] = max([2] + [cupS[b, c] + 1 for c in range(b + 1, N) if s[(a, b, c)] > 0])
            capS[a, b] = max([2] + [capS[b, c] + 1 for c in range(b + 1, N) if s[(a, b, c)] < 0])
    return [(max([1] + [cupE[a, p] for a in range(p)]), max([1] + [capE[a, p] for a in range(p)]),
             max([1] + [cupS[p, b] for b in range(p + 1, N)]), max([1] + [capS[p, b] for b in range(p + 1, N)])) for p in range(N)]
def sigclauses(N, n):
    tri = {t: i + 1 for i, t in enumerate(itertools.combinations(range(N), 3))}; cl = []
    for q in itertools.combinations(range(N), 4):
        ts = [tri[c] for c in itertools.combinations(q, 3)]
        for p, r, u in itertools.combinations(range(4), 3): cl.append([-ts[p], ts[r], -ts[u]]); cl.append([ts[p], -ts[r], ts[u]])
    for X in itertools.combinations(range(N), n):
        mid = X[1:-1]
        for m in range(1 << (n - 2)):
            lo = [X[0]] + [mid[i] for i in range(n - 2) if m >> i & 1] + [X[-1]]; up = [X[0]] + [mid[i] for i in range(n - 2) if not m >> i & 1] + [X[-1]]
            cl.append([-tri[tuple(lo[t:t+3])] for t in range(len(lo)-2)] + [tri[tuple(up[t:t+3])] for t in range(len(up)-2)])
    return tri, cl
bank = []
for N in range(5, 9):          # ALL pentagon-free signotopes, N = 5..8
    tri, cl = sigclauses(N, 5); inv = {v: t for t, v in tri.items()}; c0 = 0
    with Solver(name='cd15', bootstrap_with=cl) as S:
        while S.solve():
            m = S.get_model(); s = {inv[abs(l)]: (1 if l > 0 else -1) for l in m if abs(l) in inv}
            bank.append((f"all{N}_{c0}", N, s, 5)); c0 += 1; S.add_clause([-l for l in m if abs(l) in inv])
    print(f"n=5 N={N}: {c0} pentagon-free signotopes [{time.time()-t0:.0f}s]", flush=True)
NR = int(os.environ.get("NR", "300"))
for N in range(9, 13):         # random hexagon-free signotopes
    tri, cl = sigclauses(N, 6); inv = {v: t for t, v in tri.items()}
    with Solver(name='cd15', bootstrap_with=cl) as S:
        for r in range(NR):
            S.set_phases([v if random.random() < 0.5 else -v for v in inv])
            if not S.solve(): break
            m = S.get_model(); s = {inv[abs(l)]: (1 if l > 0 else -1) for l in m if abs(l) in inv}
            bank.append((f"rnd{N}_{r}", N, s, 6)); S.add_clause([-l for l in m if abs(l) in inv])
    print(f"n=6 N={N}: {NR} random hexagon-free signotopes [{time.time()-t0:.0f}s]", flush=True)
for f in sorted(os.listdir(D + "/runs/constructions")):
    P = [tuple(int(float(t)) for t in l.split()[-2:]) for l in open(D + "/runs/constructions/" + f) if len(l.split()) >= 2]
    N, s = sig_from_pts(P); bank.append((f, N, s, int(f.split('_')[1])))
raw = json.load(open(D + "/runs/es14_20261218/ce16.json"))
bank.append(("ce16", 16, {tuple(int(v) for v in k.strip('()').split(',')): x for k, x in raw.items()}, 6))
TYPES = {"cL_kR": (0, 3), "cL_kL": (0, 1), "cR_kR": (2, 3), "cL_cR": (0, 2), "full4": (0, 1, 2, 3)}
uni = {T: {} for T in TYPES}; stat = {}; certs = []; certsU = []
for name, N, s, n in bank:
    G = gons(N, s, n - 1); prof = profile(N, s)
    assert not gons(N, s, n), name
    # END_1 flag (ES-14 bow-tie rule): B_1 = leftmost points of (n-1)-gons; fails iff B_1 contains an (n-1)-gon
    B1 = {g[0] for g in G}; end1fail = any(set(g) <= B1 for g in G)
    cls = sorted(set(prof)); ci = {c: i for i, c in enumerate(cls)}; gm = [0] * len(G)
    for t, g in enumerate(G):
        for p in g: gm[t] |= 1 << ci[prof[p]]
    full = (1 << len(cls)) - 1; mono = any(bin(x).count('1') == 1 for x in gm)
    size = [sum(1 for p in range(N) if prof[p] == c) for c in cls]
    if len(cls) <= 14:
        PS = (not mono) and any(all((x & a) and (x & ~a & full) for x in gm) for a in range(1 << max(0, len(cls) - 1)))
        PH = any(sum(size[i] for i in range(len(cls)) if a >> i & 1) * 2 >= N and not any((x & a) == x for x in gm) for a in range(1 << len(cls)))
    else:
        cl2 = [[i + 1 for i in range(len(cls)) if x >> i & 1] for x in gm]; cl2 += [[-v for v in c] for c in cl2]
        with Solver(name='g4', bootstrap_with=cl2) as S2: PS = (not mono) and S2.solve()
        PH = None
    k = (n, N); st = stat.setdefault(k, [0, 0, 0, 0, 0, 0]); st[0] += 1; st[1] += mono; st[2] += PS; st[3] += bool(PH); st[4] += end1fail; st[5] += (end1fail and not PS)
    if not PS and len(certs) < 400: certs.append({"name": name, "N": N, "n": n, "sig": "".join('+' if s[t] > 0 else '-' for t in itertools.combinations(range(N), 3)), "PH": PH, "mono": mono, "end1fail": end1fail})
    for T, idx in TYPES.items():
        for g in G:
            key = tuple(sorted({tuple(prof[p][i] for i in idx) for p in g}))
            uni[T].setdefault(n, {}).setdefault(key, len(certsU)); 
    certsU.append({"name": name, "N": N, "n": n, "sig": "".join('+' if s[t] > 0 else '-' for t in itertools.combinations(range(N), 3))})
print("per-set (n,N): sets mono PS PH end1fail end1fail&notPS")
for k in sorted(stat): print("  ", k, stat[k])
for T in TYPES:
    for n, edges in sorted(uni[T].items()):
        vals = sorted({v for e in edges for v in e}); vi = {v: i + 1 for i, v in enumerate(vals)}; cl = []
        for e in edges:
            cl.append([vi[v] for v in e]); cl.append([-vi[v] for v in e])
        with Solver(name='g4', bootstrap_with=cl) as S: r = S.solve()
        core = []
        if not r:   # minimal set of bank sets whose gon patterns already admit no rule (deletion-based)
            by = {}
            for e, si in edges.items(): by.setdefault(si, []).append(e)
            def sat_on(sets):
                cc = []
                for si in sets:
                    for e in by[si]: cc.append([vi[v] for v in e]); cc.append([-vi[v] for v in e])
                with Solver(name='g4', bootstrap_with=cc) as S3: return S3.solve()
            core = sorted(by)
            lo = 0
            while lo < len(core):
                trial = core[:lo] + core[lo+1:]
                if not sat_on(trial): core = trial
                else: lo += 1
            json.dump([certsU[i] for i in core], open(OUT + f"/es16_core_{T}_n{n}.json", "w"))
        print(f"UNIVERSAL type={T} n={n} values={len(vals)} gon-patterns={len(edges)} rule_exists={'YES' if r else 'NO'} core_sets={len(core)} {[certsU[i]['name'] for i in core][:8]}", flush=True)
json.dump(certs, open(OUT + "/es16_profile_certs.json", "w"))
print(f"RESULT es16_profile sets={len(bank)} notPS={sum(v[0]-v[2] for v in stat.values())} notPH={sum(v[0]-v[3] for v in stat.values())} certs={len(certs)} time={time.time()-t0:.0f}s", flush=True)
