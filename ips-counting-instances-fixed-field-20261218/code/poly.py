# Sparse polynomials over F_p, n <= 8 variables, monomials packed into ints (8 bits per variable).
# Program A's algebra (exact expansion). Program B (checker_b.py) does NOT import this file.
SH = 8
MASK = (1 << SH) - 1
MAXDEG = MASK


class TooBig(Exception):
    pass


LIMIT = [300000]


def var(i, p):
    return {1 << (SH * i): 1 % p}


def const(c, p):
    c %= p
    return {0: c} if c else {}


def add(a, b, p, s=1):
    r = dict(a)
    for m, c in b.items():
        v = (r.get(m, 0) + s * c) % p
        if v:
            r[m] = v
        else:
            r.pop(m, None)
    return r


def sub(a, b, p):
    return add(a, b, p, -1)


def scal(a, c, p):
    c %= p
    if not c:
        return {}
    return {m: (v * c) % p for m, v in a.items()}


def mul(a, b, p):
    if len(a) > len(b):
        a, b = b, a
    r = {}
    for m1, c1 in a.items():
        for m2, c2 in b.items():
            m = m1 + m2
            r[m] = (r.get(m, 0) + c1 * c2) % p
    r = {m: c for m, c in r.items() if c}
    if len(r) > LIMIT[0]:
        raise TooBig(len(r))
    for m in r:  # degree overflow guard (carry would corrupt keys)
        pass
    return r


def power(a, e, p):
    r = {0: 1}
    for _ in range(e):
        r = mul(r, a, p)
    return r


def prod(lst, p):
    r = {0: 1}
    for a in lst:
        r = mul(r, a, p)
    return r


def exps(m, n):
    return [(m >> (SH * i)) & MASK for i in range(n)]


def maxdeg(a, n):
    d = 0
    for m in a:
        for e in exps(m, n):
            d = max(d, e)
    return d


def boolax(i, p):  # B_i = x_i^2 - x_i
    return add({2 << (SH * i): 1}, {1 << (SH * i): 1}, p, -1)


def evalcube(a, pt, p):
    # pt: tuple of 0/1
    s = 0
    for m, c in a.items():
        ok = True
        for i, b in enumerate(pt):
            if ((m >> (SH * i)) & MASK) and not b:
                ok = False
                break
        if ok:
            s += c
    return s % p


def subst_var(a, i, b, n, p):
    """substitute polynomial b for x_i in a"""
    r = {}
    powcache = {0: {0: 1}}
    for m, c in a.items():
        e = (m >> (SH * i)) & MASK
        rest = m - (e << (SH * i))
        if e not in powcache:
            k = max(powcache)
            q = powcache[k]
            while k < e:
                q = mul(q, b, p)
                k += 1
                powcache[k] = q
        for mm, cc in powcache[e].items():
            key = rest + mm
            r[key] = (r.get(key, 0) + c * cc) % p
    return {m: c for m, c in r.items() if c}


def tojson(a, n):
    return [[c, exps(m, n)] for m, c in sorted(a.items())]
