#!/usr/bin/env python3
"""ES-16 PROGRAM B (18 Dec 2026), independent of es16_profile.py: verifies barrier certificates.
Input: JSON list of {"N","n","sig"} (sig = '+'/'-' over itertools.combinations(range(N),3), '+' = counterclockwise).
Definitions used here (different from program A):
  chirotope chi(i,j,k) for any order (permutation sign); d inside triangle abc iff chi(abd)=chi(bcd)=chi(cad)=chi(abc);
  a set is convex iff no 4-subset has a point inside the triangle of the other three (Caratheodory);
  signotope axiom re-checked: for a<b<c<d the sequence (abc,abd,acd,bcd) changes sign at most once;
  cup = x-sorted subset whose consecutive triples are all '+', cap = all '-'; profile lengths by BRUTE FORCE over all subsets.
Claims checked per certificate: (1) the set is n-gon-free; (2) NO 2-colouring of the N points that is constant on the
full-profile classes (cL,kL,cR,kR) is free of monochromatic (n-1)-gons (all 2^N colourings enumerated);
(3) reported: whether a union of profile classes of size >= N/2 is (n-1)-gon-free.
Red: (2) must FAIL (a good colouring exists) when the profile is replaced by the point index (singleton classes)."""
import sys, json, itertools
def load(c):
    N = c["N"]; T = list(itertools.combinations(range(N), 3)); return N, c["n"], {t: (1 if ch == '+' else -1) for t, ch in zip(T, c["sig"])}
def chi(s, i, j, k):
    a = [i, j, k]; sg = 1
    for x in range(3):
        for y in range(2 - x):
            if a[y] > a[y + 1]: a[y], a[y + 1] = a[y + 1], a[y]; sg = -sg
    return sg * s[tuple(a)]
def inside(s, d, a, b, c):
    o = chi(s, a, b, c); return chi(s, a, b, d) == o and chi(s, b, c, d) == o and chi(s, c, a, d) == o
def conv4(s, Q): return not any(inside(s, Q[i], *[Q[j] for j in range(4) if j != i]) for i in range(4))
def chain_ok(s, X, sg): return all(s[(X[i], X[i+1], X[i+2])] == sg for i in range(len(X) - 2))
def run(c, red=False):
    N, n, s = load(c)
    for q in itertools.combinations(range(N), 4):
        b = [s[t] for t in itertools.combinations(q, 3)]; assert sum(b[i] != b[i+1] for i in range(3)) <= 1, "not a signotope"
    c4 = {Q: conv4(s, Q) for Q in itertools.combinations(range(N), 4)}
    isgon = lambda X: all(c4[Q] for Q in itertools.combinations(X, 4))
    assert not any(isgon(X) for X in itertools.combinations(range(N), n)), "has an n-gon"
    G = [sum(1 << p for p in X) for X in itertools.combinations(range(N), n - 1) if isgon(X)]
    def longest(p, sg, side):
        pool = [q for q in range(N) if (q < p if side == 'L' else q > p)]; best = 1
        for r in range(1, len(pool) + 1):
            for Y in itertools.combinations(pool, r):
                X = sorted(Y + (p,))
                if chain_ok(s, X, sg): best = max(best, len(X))
        return best
    prof = [(longest(p, 1, 'L'), longest(p, -1, 'L'), longest(p, 1, 'R'), longest(p, -1, 'R')) for p in range(N)]
    if red: prof = list(range(N))
    full = (1 << N) - 1; good = 0; half = False
    for col in range(1 << N):
        if any((col >> p & 1) != (col >> q & 1) for p in range(N) for q in range(N) if prof[p] == prof[q]): continue
        A, B = col, full ^ col
        if not any((g & A) == g or (g & B) == g for g in G): good += 1
        if 2 * bin(A).count('1') >= N and not any((g & A) == g for g in G): half = True
    return good, half, len(G), prof
certs = json.load(open(sys.argv[1])); lim = int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2].isdigit() else len(certs)
bad = 0; nh = 0; done = 0
for c in certs[:lim]:
    if c["N"] > 12: continue
    good, half, ng, prof = run(c); done += 1
    if good: bad += 1
    nh += (not half)
red_good = run(certs[0], red=True)[0] if certs else 0
print(f"RESULT es16_verify certs_checked={done} confirmed_no_profile_split={done-bad} disagreements={bad} no_profile_half={nh} red_singleton_classes_good_colourings={red_good}")
# --- universal mode (program B): es16_verify.py <core.json> --universal IDX   (IDX e.g. 03 = (cL,kR), 0123 = full profile)
# brute force over EVERY function f: {projected profile values in the core} -> {0,1}; the core is a barrier iff every f
# leaves some (n-1)-gon of some core set monochromatic.
if "--universal" in sys.argv:
    idx = [int(ch) for ch in sys.argv[sys.argv.index("--universal") + 1]]
    data = []
    for c in certs:
        N, n, s = load(c)
        c4 = {Q: conv4(s, Q) for Q in itertools.combinations(range(N), 4)}
        G = [X for X in itertools.combinations(range(N), n - 1) if all(c4[Q] for Q in itertools.combinations(X, 4))]
        _, _, _, prof = run(c)
        data.append([tuple(sorted({tuple(prof[p][i] for i in idx) for p in X})) for X in G])
    vals = sorted({v for d in data for e in d for v in e}); vi = {v: i for i, v in enumerate(vals)}
    E = sorted({sum(1 << vi[v] for v in e) for d in data for e in d}); full = (1 << len(vals)) - 1
    ok = [f for f in range(1 << len(vals)) if all((e & f) and (e & ~f & full) for e in E)] if len(vals) <= 22 else None
    print(f"RESULT es16_verify_universal idx={''.join(map(str, idx))} core_sets={len(certs)} values={len(vals)} patterns={len(E)} good_rules={'n/a' if ok is None else len(ok)}")
