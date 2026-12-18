"""Program B (independent of poly.py / factory36.py): checks stored IPS_LIN certificates g*f + sum h_i (x_i^2 - x_i) = 1
over F_p by evaluation at random points of F_{p^k} (log/exp tables, own irreducible polynomial search), plus
brute-force unsatisfiability of f on {0,1}^n. Red: one coefficient of h_0 is changed; it must fail.
Usage: python -I checker_b.py CERTS.jsonl [points]"""
import json, random, sys
import numpy as np

KOF = {3: 11, 5: 7, 7: 6, 11: 5, 13: 4, 2: 17}


def polymulmod(a, b, m, p):  # coefficient lists, low first; m monic of degree k
    k = len(m) - 1
    r = [0] * (2 * k)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % p
    for d in range(len(r) - 1, k - 1, -1):
        c = r[d]
        if c:
            for t in range(k + 1):
                r[d - k + t] = (r[d - k + t] - c * m[t]) % p
    return r[:k]


def primes_of(N):
    out, d = [], 2
    while d * d <= N:
        if N % d == 0:
            out.append(d)
            while N % d == 0:
                N //= d
        d += 1
    if N > 1:
        out.append(N)
    return out


def polypow(a, e, m, p):
    r = [1] + [0] * (len(m) - 2)
    while e:
        if e & 1:
            r = polymulmod(r, a, m, p)
        a = polymulmod(a, a, m, p)
        e >>= 1
    return r


def find_field(p, k, rng):
    q = p ** k
    one = [1] + [0] * (k - 1)
    x = [0, 1] + [0] * (k - 2)
    while True:
        m = [rng.randrange(p) for _ in range(k)] + [1]
        if m[0] == 0:
            continue
        # x primitive mod m <=> x^(q-1) = 1 and x^((q-1)/r) != 1 for every prime r | q-1 (then m is irreducible)
        if polypow(x, q - 1, m, p) != one or any(polypow(x, (q - 1) // r, m, p) == one for r in primes_of(q - 1)):
            continue
        exp = np.zeros(q - 1, dtype=np.int64)
        cur = one[:]
        pw = [p ** d for d in range(k)]
        for e in range(q - 1):
            exp[e] = sum(c * w for c, w in zip(cur, pw))
            top = cur[-1]
            cur = [0] + cur[:-1]
            if top:
                cur = [(c - top * mm) % p for c, mm in zip(cur, m[:k])]
        log = np.full(q, -1, dtype=np.int64)
        log[exp] = np.arange(q - 1)
        assert (log[1:] >= 0).all()
        dig = np.zeros((q, k), dtype=np.int64)
        v = np.arange(q)
        for d in range(k):
            dig[:, d] = v % p
            v //= p
        return q, exp, log, dig


class F:
    def __init__(self, p, rng):
        self.p = p
        self.k = KOF[p]
        self.q, self.exp, self.log, self.dig = find_field(p, self.k, rng)
        self.pw = p ** np.arange(self.k)

    def code(self, digs):
        return int((np.asarray(digs) % self.p) @ self.pw)

    def mul(self, a, b):
        if a == 0 or b == 0:
            return 0
        return int(self.exp[(self.log[a] + self.log[b]) % (self.q - 1)])

    def add(self, a, b):
        return self.code(self.dig[a] + self.dig[b])

    def sub(self, a, b):
        return self.code(self.dig[a] - self.dig[b])

    def evalpoly(self, terms, ptlog):
        """terms: list [c, exps]; ptlog: logs of the (nonzero) point coordinates"""
        if not terms:
            return 0
        C = np.array([t[0] % self.p for t in terms], dtype=np.int64)
        E = np.array([t[1] for t in terms], dtype=np.int64)
        keep = C != 0
        C, E = C[keep], E[keep]
        if len(C) == 0:
            return 0
        idx = (self.log[C] + E @ ptlog) % (self.q - 1)
        return self.code(self.dig[self.exp[idx]].sum(axis=0))


def check(rec, fld, rng, npts, red=False):
    p, n = rec['p'], rec['n']
    h = [list(x) for x in rec['h']]
    if red:
        nz = [i for i in range(n) if h[i]]
        i = nz[0]
        h[i] = [list(t) for t in h[i]]
        h[i][0][0] = (h[i][0][0] + 1) % p
    for _ in range(npts):
        ptlog = np.array([rng.randrange(fld.q - 1) for _ in range(n)], dtype=np.int64)
        xs = [int(fld.exp[l]) for l in ptlog]
        tot = fld.mul(fld.evalpoly(rec['g'], ptlog), fld.evalpoly(rec['f'], ptlog))
        for i in range(n):
            Bi = fld.sub(fld.mul(xs[i], xs[i]), xs[i])
            tot = fld.add(tot, fld.mul(fld.evalpoly(h[i], ptlog), Bi))
        if tot != 1:
            return False
    return True


def unsat(rec):
    p, n = rec['p'], rec['n']
    for t in range(2 ** n):
        pt = [(t >> i) & 1 for i in range(n)]
        s = 0
        for c, e in rec['f']:
            if all(pt[i] or e[i] == 0 for i in range(n)):
                s += c
        if s % p == 0:
            return False
    return True


if __name__ == '__main__':
    rng = random.Random(2026)
    npts = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    fields = {}
    nok = nbad = reds_caught = nred = nunsat = 0
    for line in open(sys.argv[1]):
        rec = json.loads(line)
        p = rec['p']
        if p not in fields:
            fields[p] = F(p, rng)
        good = check(rec, fields[p], rng, npts)
        u = unsat(rec)
        nunsat += u
        nok += good and u
        nbad += not (good and u)
        if any(rec['h']):
            nred += 1
            reds_caught += not check(rec, fields[p], rng, npts, red=True)
    print('RESULT checker_b certs=%d ok=%d bad=%d unsat_ok=%d reds_caught=%d/%d fields=%s' %
          (nok + nbad, nok, nbad, nunsat, reds_caught, nred, {p: f.q for p, f in fields.items()}))
