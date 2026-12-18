# shared PHI definitions (copied from phi.py): log, tables, OPtab, lin2sig, op2
import time, numpy as np, a19lib as L
def log(*a): print(time.strftime('%H:%M:%S'), *a, flush=True)
rng = np.random.default_rng(20261219)
def tables(sig):
    f1 = [(sig >> x) & 1 for x in range(4)]; f2 = [(sig >> (4 + y)) & 1 for y in range(4)]
    m = [[(sig >> (8 + 4 * x + y)) & 1 for y in range(4)] for x in range(4)]; return f1, f2, m
def OPtab(sig):
    f1, f2, m = tables(sig); T = np.full((5, 5), 4, np.int8)
    for x in range(5):
        for y in range(5):
            if x == 4 and y == 4: continue
            if x == 4: T[x, y] = 2 * (y >> 1) + f2[y]
            elif y == 4: T[x, y] = 2 * (x >> 1) + f1[x]
            else:
                a, b = x >> 1, y >> 1; T[x, y] = 2 * ((1 - a) if a == b else ((x & 1) ^ (y & 1))) + m[x][y]
    return T
def lin2sig(i):
    """a19lib linear sigma int -> 24-bit table sigma"""
    l1, l2, mm = L.sig_from_int(i); s = 0
    for x in range(4):
        a, b = x >> 1, x & 1
        s |= ((l1[0] * a ^ l1[1] * b ^ l1[2]) & 1) << x; s |= ((l2[0] * a ^ l2[1] * b ^ l2[2]) & 1) << (4 + x)
        for y in range(4):
            c, d = y >> 1, y & 1; s |= ((mm[0] * a ^ mm[1] * b ^ mm[2] * c ^ mm[3] * d ^ mm[4]) & 1) << (8 + 4 * x + y)
    return s
def op2(x, y, f1, f2, m):
    if x is None and y is None: return None
    if x is None: return (y[0], f2[2 * y[0] + y[1]])
    if y is None: return (x[0], f1[2 * x[0] + x[1]])
    if x[0] == y[0]: c = 1 - x[0]
    else: c = x[1] ^ y[1]
    return (c, m[2 * x[0] + x[1]][2 * y[0] + y[1]])
