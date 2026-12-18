# A-19 INVENT "tournament lexicographic product" TLEX (generalises the unique additive 3-ary rule found by the factory:
# rule 21322721 = cyclic-lex (1 > 2 > 3 > 1 on supports of size 2) + parity on the full support).
# j-ary rule on P5^j: J = support of the difference (coordinates with rho != E); if T[J] has a source (a coordinate
# beating all others in J), the colour is that coordinate's colour; else colour = parity of the colours on J
# (mode 0: NOT XOR for |J| odd, XOR for |J| even; mode 1: XOR). Tournament T on Z_j: i beats i+1..i+(j-1)/2.
import sys, time; sys.path.insert(0, '.')
import numpy as np, a19lib as L
def rule_bits(j, beats, mode):
    bits = np.zeros(3 ** j, np.int8)
    for k in range(1, 3 ** j):
        rho = [(k // 3 ** (j - 1 - i)) % 3 for i in range(j)]; J = [i for i in range(j) if rho[i]]
        src = [i for i in J if all(beats[i][l] for l in J if l != i)]
        col = [rho[i] - 1 for i in J]
        if src: c = col[J.index(src[0])]
        else:
            x = 0
            for v in col: x ^= v
            c = x ^ (1 if (mode == 0 and len(J) % 2 == 1) else 0)
        bits[k] = 1 - c
    return bits
def omega_j(j, bits, nodelimit):
    N = 5 ** j; v = np.stack([(np.arange(N) // 5 ** (j - 1 - i)) % 5 for i in range(j)], 1)
    ty = np.where(v == 0, 0, np.where((v == 1) | (v == 4), 1, 2)); code = (ty * (3 ** np.arange(j - 1, -1, -1))).sum(1)
    out = []
    for c in (1, 0):
        mem = np.nonzero((bits[code] == c) & (np.arange(N) != 0))[0]
        D = np.zeros((len(mem), len(mem)), np.int64)
        for i in range(j):
            dd = (v[mem][:, None, i] - v[mem][None, :, i]) % 5; D = D * 3 + np.where(dd == 0, 0, np.where((dd == 1) | (dd == 4), 1, 2))
        M = bits[D] == c; np.fill_diagonal(M, False); r = L.omega(M, nodelimit=nodelimit); out.append((1 + r[0], r[3]))
    return out
t0 = time.time()
for j in (3, 4, 5):
    for mode in (0, 1):
        if j % 2: beats = [[(l - i) % j in range(1, (j + 1) // 2) for l in range(j)] for i in range(j)]
        else:
            beats = [[(l - i) % j in range(1, j // 2) for l in range(j)] for i in range(j)]
            for i in range(j // 2): beats[i][i + j // 2] = True
        b = rule_bits(j, beats, mode); o = omega_j(j, b, 3_000_000 if j == 5 else 0)
        w = max(x[0] for x in o); ex = all(x[1] for x in o)
        print('TLEX j', j, 'mode', mode, 'N', 5 ** j, 'omega(R,B)', [x[0] for x in o], 'exact' if ex else 'LOWER', 'base %.4f' % ((5 ** j) ** (1 / (w + 1))), 'additive 2j =', 2 * j, 'secs %.0f' % (time.time() - t0), flush=True)
