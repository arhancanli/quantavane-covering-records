#!/usr/bin/env python3
"""ES-17 program B (Python, exact integers). Independent of program A (es17_splitA.c).

1. Builds the Erdos-Szekeres construction E_n (blocks T_i = cup-cap sets with no (i+2)-cup and no (n-i)-cap,
   i = 0..n-2, placed on a steep cup with all inter-block slopes far above all intra-block slopes) with exact
   integer coordinates, and verifies by brute force: no 3 collinear, |E_n| = 2^(n-2), largest convex polygon = n-1.
2. Enumerates EVERY strict line split of a point set as a prefix of the order of the points by projection on a
   direction just off a critical direction (normal of a pair); every linear order by projection occurs this way.
3. Tests LINESPLIT(n): is some split with both sides (n-1)-gon-free?  Convexity here = every 4-subset convex
   (no point in the triangle of three others); search = incremental convex-set extension (no DP).
4. Checks the parity colouring (even blocks / odd blocks) and Lemma B (T_i u T_{i+1} has an (n-1)-gon).
Usage: es17_lineB.py es N [--write file]   |   es17_lineB.py file n   (file: 'x y' per line)
"""
import sys, itertools, json
from fractions import Fraction
from math import comb, ceil

def orient(P, a, b, c):
    v = (P[b][0]-P[a][0])*(P[c][1]-P[a][1]) - (P[b][1]-P[a][1])*(P[c][0]-P[a][0])
    return (v > 0) - (v < 0)

def maxslope(pts):
    s = Fraction(0)
    for (x1, y1), (x2, y2) in itertools.combinations(pts, 2):
        assert x1 != x2
        s = max(s, abs(Fraction(y2-y1, x2-x1)))
    return s

def norm(pts):
    mx = min(p[0] for p in pts); my = min(p[1] for p in pts)
    return sorted((x-mx, y-my) for x, y in pts)

def cupcap(k, l):
    """no k-cup, no l-cap; size C(k+l-4, k-2); x strictly increasing."""
    if k <= 2 or l <= 2:
        return [(0, 0)]
    A = norm(cupcap(k-1, l)); B = norm(cupcap(k, l-1))
    sig = max(maxslope(A), maxslope(B))
    dx = max(p[0] for p in A) + 1
    span = max(p[0] for p in B) + dx
    dy = ceil(sig*span) + max(p[1] for p in A) + 1
    return norm(A + [(x+dx, y+dy) for x, y in B])

def longest_chain(pts, cup=True):
    pts = sorted(pts); m = len(pts); best = min(m, 2)
    L = {}
    for j in range(m):
        for i in range(j):
            L[(i, j)] = 2
            for h in range(i):
                o = orient(pts, h, i, j)
                if (o > 0 if cup else o < 0) and L[(h, i)]+1 > L[(i, j)]:
                    L[(i, j)] = L[(h, i)]+1
            best = max(best, L[(i, j)])
    return best

def es_set(n):
    blocks = []
    for i in range(n-1):
        T = norm(cupcap(i+2, n-i))
        assert len(T) == comb(n-2, i)
        if len(T) > 1:
            assert longest_chain(T, True) <= i+1 and longest_chain(T, False) <= n-i-1, (n, i)
        blocks.append(T)
    sig = max([maxslope(T) for T in blocks if len(T) > 1] + [Fraction(1)])
    W = max(max(p[0] for p in T) for T in blocks); H = max(max(p[1] for p in T) for T in blocks)
    G = 1000*(W+H+1); S = ceil(1000*sig) + 1
    pts, lab = [], []; Xo = 0; Yo = 0
    for i, T in enumerate(blocks):
        pts += [(x+Xo, y+Yo) for x, y in T]; lab += [i]*len(T)
        Xo += G; Yo += S*(i+1)*G
    return pts, lab

class Gon:
    def __init__(self, P):
        self.P = P; n = len(P)
        self.O = [[[orient(P, a, b, c) for c in range(n)] for b in range(n)] for a in range(n)]
    def inside(self, x, y, z, w):
        O = self.O
        return O[y][z][x] == O[z][w][x] == O[w][y][x]
    def c4(self, a, b, c, d):
        return not (self.inside(a, b, c, d) or self.inside(b, a, c, d) or self.inside(c, a, b, d) or self.inside(d, a, b, c))
    def has_gon(self, S, m):
        S = sorted(S)
        if len(S) < m: return False
        if m <= 3: return True
        def ext(cur, start):
            if len(cur) == m: return True
            for t in range(start, len(S) - (m-len(cur)) + 1):
                x = S[t]
                if len(cur) >= 3 and not all(self.c4(a, b, c, x) for a, b, c in itertools.combinations(cur, 3)):
                    continue
                if ext(cur+[x], t+1): return True
            return False
        return ext([], 0)
    def maxgon(self, S):
        m = 3
        while self.has_gon(S, m+1): m += 1
        return min(m, len(S))

def line_splits(P):
    """all {A,B} (both nonempty) cut by a line: prefixes of projection orders near every critical direction."""
    n = len(P); full = (1 << n) - 1
    C = max(max(abs(p[0]) for p in P), max(abs(p[1]) for p in P))*2 + 1
    M = 16*C*C + 1
    out = set()
    for p, q in itertools.combinations(range(n), 2):
        vx, vy = P[q][0]-P[p][0], P[q][1]-P[p][1]
        for s in (1, -1):
            for t in (1, -1):
                ux, uy = s*(M*(-vy) + t*vx), s*(M*vx + t*vy)
                pr = sorted(range(n), key=lambda r: P[r][0]*ux + P[r][1]*uy)
                vals = [P[r][0]*ux + P[r][1]*uy for r in pr]
                assert len(set(vals)) == n, "tie in projection"
                mask = 0
                for r in pr[:-1]:
                    mask |= 1 << r
                    out.add(min(mask, full ^ mask))
    return out

def run(P, n, lab=None, tag=""):
    N = len(P)
    for a, b, c in itertools.combinations(range(N), 3):
        assert orient(P, a, b, c) != 0, "collinear"
    g = Gon(P)
    mg = g.maxgon(list(range(N)))
    res = {"tag": tag, "n": n, "N": N, "maxgon": mg, "ngon_free": mg <= n-1,
           "maxabs": max(max(abs(x), abs(y)) for x, y in P)}
    splits = line_splits(P); res["line_splits"] = len(splits)
    good = []; maxcut = 0
    for mask in sorted(splits):
        A = [r for r in range(N) if mask >> r & 1]; B = [r for r in range(N) if not mask >> r & 1]
        if lab is not None:
            cut = sum(1 for i in set(lab) if any(lab[r] == i for r in A) and any(lab[r] == i for r in B))
            maxcut = max(maxcut, cut)
        if not g.has_gon(A, n-1) and not g.has_gon(B, n-1):
            good.append(sorted(A))
    res["good_line_splits"] = len(good); res["first_good"] = good[0] if good else None
    if lab is not None:
        xs = [P[r][0] for r in range(N)]; assert xs == sorted(xs)
        res["reps_form_cup"] = all(orient(P, a, b, c) > 0 for a, b, c in itertools.combinations(range(N), 3)
                                   if lab[a] < lab[b] < lab[c])
        res["max_blocks_cut_by_a_line"] = maxcut
        ev = [r for r in range(N) if lab[r] % 2 == 0]; od = [r for r in range(N) if lab[r] % 2 == 1]
        res["parity_split_ok"] = (not g.has_gon(ev, n-1)) and (not g.has_gon(od, n-1))
        res["lemmaB_adjacent_blocks_have_(n-1)gon"] = all(
            g.has_gon([r for r in range(N) if lab[r] in (i, i+1)], n-1) for i in range(n-2))
    return res

if __name__ == "__main__":
    if sys.argv[1] == "es":
        n = int(sys.argv[2]); P, lab = es_set(n)
        if "--write" in sys.argv:
            with open(sys.argv[sys.argv.index("--write")+1], "w") as f:
                for (x, y), i in zip(P, lab): f.write(f"{x} {y} {i}\n")
        if "--writeonly" in sys.argv: sys.exit(0)
        r = run(P, n, lab, f"E_{n}")
    else:
        P = [tuple(int(v) for v in line.split()[:2]) for line in open(sys.argv[1]) if line.strip() and not line.startswith("#")]
        n = int(sys.argv[2]); r = run(P, n, None, sys.argv[1].split("/")[-1])
    print(json.dumps(r))
    print(f"RESULT es17_lineB {r['tag']} n={r['n']} N={r['N']} maxgon={r['maxgon']} line_splits={r['line_splits']} "
          f"good={r['good_line_splits']} LINESPLIT={'HOLDS' if r['good_line_splits'] else 'FAILS'}")
