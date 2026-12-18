#!/usr/bin/env python3
"""ES-14 program 2 (18 Dec 2026), written from the definitions, independent of es13_cegar.py.
Input: signotope JSON {"(i, j, k)": +-1}. Checks: (1) signotope axiom on every 4-set; (2) cups/caps: all-triples
definition == consecutive-triples definition on every subset of size <= 6; (3) largest convex subset by the
Caratheodory definition (no point inside a triangle of 3 others, alternating chirotope) - must be < n;
(4) PART(n) in this order: (I) DFS over all class assignments, no counting prune; (II) counting-forced enumeration.
Usage: es14_ce_check.py FILE n"""
import sys, json, itertools
F, n = sys.argv[1], int(sys.argv[2])
raw = json.load(open(F)); S = {tuple(int(v) for v in k.strip('()').split(',')): int(s) for k, s in raw.items()}
N = 1 + max(max(t) for t in S)
def chi(a, b, c):
    t = [a, b, c]; s = 1
    for i in range(3):
        for j in range(2 - i):
            if t[j] > t[j+1]: t[j], t[j+1] = t[j+1], t[j]; s = -s
    return s * S[tuple(t)]
# (1)
bad = 0
for q in itertools.combinations(range(N), 4):
    seq = [S[c] for c in itertools.combinations(q, 3)]
    bad += sum(seq[i] != seq[i+1] for i in range(3)) > 1
print("signotope_axiom_violations", bad)
# (2)
def chain_all(X, s): return all(S[t] == s for t in itertools.combinations(X, 3))
def chain_con(X, s): return all(S[(X[i], X[i+1], X[i+2])] == s for i in range(len(X)-2))
mism = 0
for k in range(3, 7):
    for X in itertools.combinations(range(N), k):
        for s in (1, -1): mism += chain_all(X, s) != chain_con(X, s)
print("cup_definition_mismatches", mism)
# (3) Caratheodory convex position
def inside(p, a, b, c):
    o = chi(a, b, c); return chi(a, b, p) == o and chi(b, c, p) == o and chi(c, a, p) == o
def convex(X):
    for q in itertools.combinations(X, 4):
        for i in range(4):
            if inside(q[i], *[q[j] for j in range(4) if j != i]): return False
    return True
best = 0
for k in range(3, n+1):
    if any(convex(X) for X in itertools.combinations(range(N), k)): best = k
    else: break
print("largest_convex_subset", best, "(n-gon free:", best < n, ")")
# (4-I) DFS, cups = +1 chains, caps = -1 chains (PART is symmetric under the swap a <-> n+2-a)
cls = list(range(2, n+1)); nodes = [0]
members = {a: [] for a in cls}; L = {a: {} for a in cls}   # L[a][(q,p)] = (longest +chain ending q,p ; longest -chain)
def try_add(a, p):
    b = n + 2 - a; new = {}
    for q in members[a]:
        cu = ca = 2
        for r in members[a]:
            if r < q:
                lu, la = L[a][(r, q)]
                if S[(r, q, p)] == 1: cu = max(cu, lu + 1)
                else: ca = max(ca, la + 1)
        if cu >= a or ca >= b: return None
        new[(q, p)] = (cu, ca)
    if a <= 1 + 0 or (a == 2 and members[a]) or (b == 2 and members[a]): return None
    return new
sol = []
def dfs(p):
    nodes[0] += 1
    if p == N: return True
    for a in cls:
        new = try_add(a, p)
        if new is None: continue
        members[a].append(p); L[a].update(new); sol.append(a)
        if dfs(p + 1): return True
        members[a].pop(); sol.pop()
        for k in new: del L[a][k]
    return False
ok = dfs(0)
print("PART_DFS", "SAT" if ok else "UNSAT", "nodes", nodes[0], ("classes " + str(sol)) if ok else "")
# (4-II) counting-forced (valid only when N = 2^(n-2), n = 6): sizes 1,4,6,4,1
if n == 6 and N == 16:
    cup4 = [sum(1 << i for i in X) for X in itertools.combinations(range(N), 4) if chain_con(X, 1)]
    cap4 = [sum(1 << i for i in X) for X in itertools.combinations(range(N), 4) if chain_con(X, -1)]
    mid = [sum(1 << i for i in X) for X in itertools.combinations(range(N), 6)
           if not any(chain_con(Y, 1) or chain_con(Y, -1) for Y in itertools.combinations(X, 4))]
    full = (1 << N) - 1; found = 0
    for M in mid:
        R = full & ~M
        cu = [c for c in cup4 if c & R == c]; ca = [c for c in cap4 if c & R == c]
        if any(u & v == 0 for u in cu for v in ca): found += 1
    print("PART_COUNT 4-cups", len(cup4), "4-caps", len(cap4), "free 6-sets", len(mid), "6-sets completing", found,
          "=>", "SAT" if found else "UNSAT")
