# Referee's own W machinery (exact integer multiplicities, float logs). Written from scratch 19 Dec 2026.
import math
LN = math.log
def bits(x):
    i = 0
    while x:
        if x & 1: yield i
        x >>= 1; i += 1
def union(F):
    u = 0
    for T in F: u |= T
    return u
def Hm(mult, S, tot):
    d = {}
    for T, c in mult.items():
        k = T & S; d[k] = d.get(k, 0) + c
    return -sum(c / tot * LN(c / tot) for c in d.values())
def levels(mult):
    U = 0
    for T in mult: U |= T
    cnt = {x: sum(c for T, c in mult.items() if T >> x & 1) for x in bits(U)}
    qs = sorted(set(cnt.values()), reverse=True)
    out = []
    for q in qs:
        out.append((q, sum(1 << x for x in cnt if cnt[x] == q)))
    return out, cnt
def Wmu(mult):
    tot = sum(mult.values()); lv, cnt = levels(mult)
    J = 0.0; S = 0
    for i, (q, Lmask) in enumerate(lv):
        qn = lv[i + 1][0] if i + 1 < len(lv) else 0
        S |= Lmask
        J += (q - qn) / tot * Hm(mult, S, tot)
    U = 0
    for T in mult: U |= T
    return 2 * J - Hm(mult, U, tot)
def W(F):
    return Wmu({T: 1 for T in set(F)})
def trace(F, X):
    return sorted({T & X for T in F})
def push(F, X):
    d = {}
    for T in F: d[T & X] = d.get(T & X, 0) + 1
    return d
def uc_with_empty(n):
    """DFS over subsets in increasing order; a set must be included iff it is a union of included sets."""
    N = 1 << n; NB = (N + 7) // 8
    tab = [[[0] * 256 for _ in range(NB)] for _ in range(N)]
    for S in range(N):
        for b in range(NB):
            for v in range(256):
                r = 0
                for k in range(8):
                    if v >> k & 1:
                        A = 8 * b + k
                        if A < N: r |= 1 << (S | A)
                tab[S][b][v] = r
    out = []
    def un(S, fam):
        r = 0; t = tab[S]; b = 0
        while fam:
            r |= t[b][fam & 255]; fam >>= 8; b += 1
        return r
    def rec(S, fam, forced):
        if S == N:
            out.append(fam); return
        if not (forced >> S & 1):
            rec(S + 1, fam, forced)
        f2 = fam | (1 << S)
        rec(S + 1, f2, forced | un(S, f2))
    rec(1, 1, 0)
    return out
def fam_list(mask):
    return [S for S in range(mask.bit_length()) if mask >> S & 1]
