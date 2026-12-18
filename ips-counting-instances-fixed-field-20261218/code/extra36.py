"""Extra exact checks for P-ROUTE-36 (program A algebra from poly.py; independent constructions).
(a) Lemma 36.F: for random formulas C over F_p (sums, products, constants, variables), the gate-wise Frobenius
    certificate satisfies C^p - C = sum cert_i B_i exactly. Red: drop the product-rule p-th powers (use v_l instead of v_l^p).
(b) Thm 36.G' constructive part over F_9 (p = 3): for random Galois-stable point sets T in F_9^n, build Phi_O (must have
    F_3 coefficients, Phi_O(0) = Phi_O(1) = 1), V_O = (1 - Phi_O)/B exactly, h^T, check sum h^T_j B_j = P (1 - chi)
    exactly and chi(y) = 0 for all y in T. Red: use phi_y without the normaliser (Phi_O(0) != 1 -> division fails).
Usage: python -I extra36.py LOGFILE"""
import os, random, sys, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from poly import *  # noqa

out = open(sys.argv[1], 'w')


def log(*a):
    out.write(' '.join(map(str, a)) + '\n'); out.flush()


def rand_formula(rng, n, p, d):
    if d == 0 or rng.random() < 0.25:
        return ('x', rng.randrange(n)) if rng.random() < 0.8 else ('c', rng.randrange(p))
    return (rng.choice('+*'), [rand_formula(rng, n, p, d - 1) for _ in range(rng.choice([2, 2, 3]))])


def frob(nd, n, p, red=False):
    t = nd[0]
    if t == 'x':
        i = nd[1]
        geo = {}
        q = {0: 1}
        for _ in range(p - 1):
            geo = add(geo, q, p); q = mul(q, var(i, p), p)
        return var(i, p), {i: geo}
    if t == 'c':
        return const(nd[1], p), {}
    kids = [frob(k, n, p, red) for k in nd[1]]
    vals = [k[0] for k in kids]
    cert = {}
    if t == '+':
        for _, c in kids:
            for i, h in c.items():
                cert[i] = add(cert.get(i, {}), h, p)
        v = {}
        for x in vals:
            v = add(v, x, p)
        return v, cert
    for k in range(len(kids)):
        pre = [x if red else power(x, p, p) for x in vals[:k]]
        m = prod(pre + vals[k + 1:], p)
        for i, h in kids[k][1].items():
            cert[i] = add(cert.get(i, {}), mul(m, h, p), p)
    return prod(vals, p), cert


def part_a(rng):
    ok = bad = reds = nred = 0
    for trial in range(300):
        p = rng.choice([2, 3, 5]); n = rng.randint(2, 4)
        C = rand_formula(rng, n, p, 3 if p < 5 else 2)
        try:
            v, cert = frob(C, n, p)
            lhs = sub(power(v, p, p), v, p)
            rhs = {}
            for i, h in cert.items():
                rhs = add(rhs, mul(h, boolax(i, p), p), p)
            good = lhs == rhs
            ok += good; bad += not good
            v2, cert2 = frob(C, n, p, red=True)
            rhs2 = {}
            for i, h in cert2.items():
                rhs2 = add(rhs2, mul(h, boolax(i, p), p), p)
            if rhs2 != rhs:  # red only meaningful when it changes something
                nred += 1
                reds += rhs2 != lhs
        except TooBig:
            pass
    log('RESULT lemma36F formulas_ok=%d bad=%d reds_caught=%d/%d' % (ok, bad, reds, nred))


# ---- F_9 = F_3[i]/(i^2 + 1), elements (a, b) = a + b i ----
P3 = 3


def fadd(u, v): return ((u[0] + v[0]) % 3, (u[1] + v[1]) % 3)
def fsub(u, v): return ((u[0] - v[0]) % 3, (u[1] - v[1]) % 3)
def fmul(u, v): return ((u[0] * v[0] - u[1] * v[1]) % 3, (u[0] * v[1] + u[1] * v[0]) % 3)


def finv(u):
    for a in range(3):
        for b in range(3):
            if fmul(u, (a, b)) == (1, 0):
                return (a, b)
    raise ZeroDivisionError


def frobe(u): return (u[0], (-u[1]) % 3)


def upmul(a, b):  # univariate polys over F_9, low first
    r = [(0, 0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = fadd(r[i + j], fmul(x, y))
    return r


def phi(yj, red=False):
    al = fmul((2, 0), finv(yj))          # -1/yj  (2 = -1 mod 3)
    be = finv(fsub((1, 0), yj))           # 1/(1 - yj)
    lin = [(0, 0), (1, 0)]
    f1 = [fsub((0, 0), yj), (1, 0)]       # x - yj
    f2 = [al, fsub(be, al)]               # al (1 - x) + be x
    return f1 if red else upmul(f1, f2)


def feval_multi(a, pt, n):
    s = (0, 0)
    for m, c in a.items():
        t = (c, 0)
        for i, e in enumerate(exps(m, n)):
            for _ in range(e):
                t = fmul(t, pt[i])
        s = fadd(s, t)
    return s


def part_b(rng):
    ok = bad = reds = 0
    F9 = [(a, b) for a in range(3) for b in range(3)]
    for trial in range(60):
        n = rng.randint(2, 3)
        pts = set()
        for _ in range(rng.randint(1, 5)):
            y = tuple(rng.choice(F9) for _ in range(n))
            if all(c in ((0, 0), (1, 0)) for c in y):
                continue
            pts.add(y); pts.add(tuple(frobe(c) for c in y))
        if not pts:
            continue
        orbits = []
        seen = set()
        for y in sorted(pts):
            if y in seen:
                continue
            O = {y, tuple(frobe(c) for c in y)}
            seen |= O
            orbits.append(sorted(O))
        # P vanishing on the cube: random combination of B's
        P = {}
        for i in range(n):
            P = add(P, mul({rng.randrange(3 ** 4): rng.randrange(1, 3)} if False else
                           {(rng.randrange(2) << (SH * rng.randrange(n))): rng.randrange(1, 3)}, boolax(i, 3), 3), 3)
        if not P:
            continue
        chi = {0: 1}
        h = [{} for _ in range(n)]
        good = True
        for O in orbits:
            j = min(k for k in range(n) if O[0][k] not in ((0, 0), (1, 0)))
            U = [(1, 0)]
            for y in O:
                U = upmul(U, phi(y[j]))
            if any(c[1] for c in U):
                good = False; break
            Phi = {(d << (SH * j)): c[0] for d, c in enumerate(U) if c[0]}
            num = sub({0: 1}, Phi, 3)
            # exact division by B_j (univariate in x_j)
            q, rem = {}, dict(num)
            while rem:
                m = max(rem)
                e = (m >> (SH * j)) & MASK
                if e < 2:
                    break
                t = {m - (2 << (SH * j)): rem[m]}
                q = add(q, t, 3); rem = sub(rem, mul(t, boolax(j, 3), 3), 3)
            if rem:
                good = False; break
            h[j] = add(h[j], mul(P, mul(q, chi, 3), 3), 3)
            chi = mul(chi, Phi, 3)
        if good:
            lhs = {}
            for i in range(n):
                lhs = add(lhs, mul(h[i], boolax(i, 3), 3), 3)
            good = lhs == mul(P, sub({0: 1}, chi, 3), 3)
            good = good and all(feval_multi(chi, y, n) == (0, 0) for y in pts)
            good = good and all(feval_multi(chi, tuple((b, 0) for b in c), n) == (1, 0)
                                for c in itertools.product([0, 1], repeat=n))
        ok += good; bad += not good
        # red: un-normalised factor -> Phi(0), Phi(1) != 1 in general -> division by B must fail or chi != 1 on cube
        O = orbits[0]; j = min(k for k in range(n) if O[0][k] not in ((0, 0), (1, 0)))
        U = [(1, 0)]
        for y in O:
            U = upmul(U, phi(y[j], red=True))
        reds += not (U and sum((c for c in U), (0, 0)) == (1, 0) and U[0] == (1, 0)) if False else \
            not (U[0] == (1, 0) and _sumc(U) == (1, 0))
    log('RESULT thm36Gprime_F9 sets_ok=%d bad=%d reds_caught=%d/%d' % (ok, bad, reds, ok + bad))


def _sumc(U):
    s = (0, 0)
    for c in U:
        s = fadd(s, c)
    return s


if __name__ == '__main__':
    rng = random.Random(3636)
    part_a(rng)
    part_b(rng)
