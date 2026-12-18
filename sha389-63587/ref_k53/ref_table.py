# ref_table.py (REFEREE K-53): Manin-symbol table of the PARI plus symbol of 389a1, validated against mseval on random paths,
# and pure-PARI T_j(p) at small p (direct Fermat quotients, mseval per a) to validate refT.c.
import sys, random, subprocess, cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9) if False else None
gp = pari
gp('E = ellinit([0,1,1,-2,0]); [M, xp] = msfromell(E, 1);')
assert int(gp('ellglobalred(E)[1]')) == 389
N = 389
def ev(s): return gp(f'mseval(M, xp, {s})')
tab = []
for c in range(N):
    tab.append(ev('[0, oo]') if c == 0 else ev(f'[0, 1/{c}]'))
tab.append(ev('[oo, 0]'))
assert all(t.type() == 't_INT' for t in tab), [t.type() for t in tab[:3]]
tab = [int(t) for t in tab]
print("TABLE min max gcd", min(tab), max(tab), __import__('math').gcd(*tab), "sum", sum(tab))
open('ref_table.txt', 'w').write(' '.join(map(str, tab)) + '\n')
inv = [0] + [pow(d, N-2, N) for d in range(1, N)]
def cfsym(a, m):
    r0, r1, q2, q1, k, s = a, m, 1, 0, 0, 0
    while True:
        b, rem = divmod(r0, r1); qk = (b * q1 + q2) % N
        c = qk if k & 1 else (-qk) % N; d = q1
        s += tab[(c * inv[d]) % N if d else 389]
        q2, q1, k = q1, qk, k + 1
        if rem == 0: return s
        r0, r1 = r1, rem
random.seed(18122026); bad = 0
for _ in range(400):
    m = random.randint(2, 10**9); a = random.randint(1, m - 1)
    if __import__('math').gcd(a, m) != 1: continue
    if cfsym(a, m) != int(ev(f'[oo, {a}/{m}]')): bad += 1
print("VALIDATE cf-vs-mseval random paths bad =", bad)
def Tpari(p):
    m = p * p; T = [0, 0, 0, 0]; ex = 0
    for a in range(1, m):
        if a % p == 0: continue
        v = int(ev(f'[oo, {a}/{m}]')); ex += v
        s = (-((pow(a, p - 1, m) - 1) // p)) % p
        bs = [1, s, s * (s - 1) // 2, s * (s - 1) * (s - 2) // 6]
        for j in range(4): T[j] = (T[j] + v * bs[j]) % p
    return T, ex
for p in [5, 7, 11, 13, 37, 101]:
    T, ex = Tpari(p)
    out = subprocess.run(['./refT', 'ref_table.txt', str(p), '1'], capture_output=True, text=True).stdout.split()
    o2 = subprocess.run(['./refT', 'ref_table.txt', str(p)], capture_output=True, text=True).stdout.split()
    print(f"SMALL p={p} PARI T={T} exact={ex} | refT full {out[2:6]} {out[6]} | half {o2[2:6]} {o2[6]}")
