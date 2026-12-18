# C-1 program 2 (independent of factory.py): rebuild each witness from (p, e, sign vectors) with its OWN primitive root
# search and its OWN class map (repeated multiplication table, no numpy), check the GS condition with pure-Python PAF, then
# build the Goethals-Seidel array H(4p) and check H H^T = 4p I exactly (Python integers on rows). Reds: one entry flipped
# in A must FAIL. Note: a template's classes are defined relative to a generator; we use the generator recorded in the
# witness only to fix the labelling of classes, after checking independently that it is a primitive root.
# Usage: python -I verify2.py survivors.jsonl [maxp_for_full_H]
import sys, json

def is_prim(g, p):
    x, seen = 1, 0
    for k in range(1, p):
        x = x * g % p
        if x == 1: return k == p - 1
    return False

def seqs(p, e, g, signs):
    cls = [None] * p; x = 1
    for u in range(p - 1):
        cls[x] = u % e; x = x * g % p
    out = []
    for s in signs:
        out.append([s[0] if y == 0 else s[1 + cls[y]] for y in range(p)])
    return out

def paf(a, d):
    n = len(a); return sum(a[i] * a[(i + d) % n] for i in range(n))

def gs_ok(A):
    p = len(A[0])
    return all(sum(paf(a, d) for a in A) == 0 for d in range(1, p))

def gs_matrix(A):
    p = len(A[0])
    def circ(a): return [[a[(j - i) % p] for j in range(p)] for i in range(p)]
    def T(M): return [list(r) for r in zip(*M)]
    def R(M): return [list(reversed(r)) for r in M]   # M * back-identity: reverse columns
    def neg(M): return [[-v for v in r] for r in M]
    a, b, c, d = (circ(x) for x in A)
    rows = [[a, R(b), R(c), R(d)],
            [neg(R(b)), a, R(T(d)), neg(R(T(c)))],
            [neg(R(c)), neg(R(T(d))), a, R(T(b))],
            [neg(R(d)), R(T(c)), neg(R(T(b))), a]]
    H = []
    for br in rows:
        for i in range(p):
            H.append(sum((blk[i] for blk in br), []))
    return H

def hht_ok(H):
    import numpy as np
    M = np.array(H, dtype=np.float64); n = len(H)   # float64 BLAS is exact here: every entry of H H^T is an integer <= n < 2^53
    return bool((M @ M.T == n * np.eye(n)).all())

def hht_ok_py(H):
    n = len(H)
    for i in range(n):
        ri = H[i]
        if sum(v * v for v in ri) != n: return False
        for j in range(i + 1, n):
            if sum(x * y for x, y in zip(ri, H[j])) != 0: return False
    return True

if __name__ == '__main__':
    path = sys.argv[1]; maxp = int(sys.argv[2]) if len(sys.argv) > 2 else 120
    nok = nbad = nH = nred = 0; cov = set()
    for line in open(path):
        r = json.loads(line); p, e, g = r['p'], r['e'], r['g']
        assert is_prim(g, p)
        A = seqs(p, e, g, r['witness_signs'])
        ok = gs_ok(A)
        if ok and p <= maxp:
            H = gs_matrix(A); okH = hht_ok(H)
            A2 = [list(x) for x in A]; A2[0][1] = -A2[0][1]
            red = hht_ok(gs_matrix(A2))
            ok = ok and okH and not red; nH += 1; nred += (not red)
        if ok: nok += 1; cov.add(p)
        else: nbad += 1; print('FAIL', p, e)
    print('RESULT verify2 witnesses_ok=%d bad=%d full_H_checked=%d reds_failed_as_required=%d primes=%s'
          % (nok, nbad, nH, nred, sorted(cov)))
