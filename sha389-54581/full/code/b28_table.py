# B-II.8 consolidated table: every lane certificate below/at 48,859 (supersingular Theorem 2 and ordinary 48,859 Theorem 1).
# Reads the run records (no recomputation of modular symbols), checks A = B where both exist, recomputes the final
# mod-p inequalities, recounts a_p for every prime < 50,000 by its own numpy point count, writes the Lean data file.
# Usage: PY -I code/b28_table.py   (cwd-free; ~20 s, < 300 MB). Output: RESULT line; lean/B28Data.lean.
import json, re, sys, os
import numpy as np
F = '$BSD'
R = F + '/full/runs'
def jl(path):
    out = {}
    for line in open(path):
        try: r = json.loads(line)
        except Exception: continue
        if isinstance(r, dict) and 'p' in r: out[r['p']] = r
    return out
rows = {}   # p -> dict(T2, r0, src list)
def add(p, T2, r0, src):
    d = rows.setdefault(p, {'vals': set(), 'src': []}); d['vals'].add((T2 % p, r0 % p)); d['src'].append(src)
# (a) m2ss table (22 Nov, refereed): c+_2 and Reg_gamma first coordinate; T_2 = -c+_2
for p, c2, r0 in [(107, 21, 43), (599, 56, 571), (1049, 847, 101), (2957, 2547, 205)]:
    add(p, -c2, r0, 'm2ss/ROUTE_M2SS.md table (A route m2ss)')
# (b) m2ss chain_ss (22 Nov): 6661, 8263, 9397, 9551
for line in open(F + '/m2ss/chain_ss_20261122_0458.log'):
    try: r = json.loads(line)
    except Exception: continue
    if not isinstance(r, dict) or 'cplus_mod_p' not in r: continue
    p = r['p']; c2 = r['cplus_mod_p'][2]; r0 = int(re.match(r'\s*(\d+)', r['Reg_gamma'][0]).group(1))
    assert r['v_Reg_gamma'][0] == 0
    add(p, -c2, r0, 'm2ss/chain_ss_20261122_0458.log')
# (c) 25 Nov certificate runs (A, B) and 15 Dec runs (A, B)
srcs = [(R + '/sha389_20261125/sha389_A.jsonl', 'A'), (R + '/sha389_20261125/sha389_B.jsonl', 'B'),
        (R + '/sha389_20261125b/sha389_B.jsonl', 'B')]
for q in (31799, 34781, 36263, 45161):
    for g in 'AB': srcs.append((R + f'/ss_20261215/{g}/p{q}/sha389_{g}.jsonl', g))
for path, g in srcs:
    for p, r in jl(path).items():
        if r.get('type') == 'ss' and r.get('CERT') and 'Reg_gamma0_mod_p' in r:
            assert r['T'][0] == r['T'][1] == 0 and r['v_Reg_gamma'][0] == 0
            add(p, r['T'][2], r['Reg_gamma0_mod_p'], os.path.relpath(path, F) + ':' + g)
# (d) T_2 only records (A/B) for the m2ss primes: must agree with -c+_2
tonly = {}
for path, g in srcs[:3]:
    for p, r in jl(path).items():
        if r.get('a_p') == 0: tonly.setdefault(p, set()).add(r['T'][2] % p)
# ordinary 48,859
ordA = jl(R + '/queue_20261215/sample_48859/A/b48859/a1/sha389_A.jsonl')[48859]
ordB = jl(R + '/queue_20261215/sample_48859/B/b48859/a1/sha389_B.jsonl')[48859]
assert ordA['T'] == ordB['T'] and ordA['a_p'] == ordB['a_p'] == 96
# own point count: a_p for every prime p < 50,000
def primes(n):
    s = np.ones(n, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0].tolist()
P = primes(50000)
ap = {}
for p in P:
    if p in (2, 389): continue
    x = np.arange(p, dtype=np.int64)
    v = (4 * ((x * x % p) * x % p + x * x % p - 2 * x) + 1) % p
    sq = np.zeros(p, bool); sq[(x * x) % p] = True
    cnt = int(np.count_nonzero(v == 0)) + 2 * int(np.count_nonzero(sq[v] & (v != 0)))
    ap[p] = p - cnt          # #E = cnt + 1 (point at infinity), a_p = p + 1 - #E
ss = [p for p in P if p < 48859 and p not in (2, 389) and ap[p] == 0]
good_ord_odd = [p for p in P if 2 < p < 48859 and p != 389 and ap[p] != 0]
bad = []
for p in sorted(rows):
    vals = rows[p]['vals']
    if len(vals) != 1: bad.append((p, 'A!=B', vals)); continue
    T2, r0 = next(iter(vals))
    if not (T2 != 0 and r0 != 0 and (2 * r0 - T2) % p == 0): bad.append((p, 'S', T2, r0))
    if p in tonly and tonly[p] != {T2}: bad.append((p, 'Tonly', tonly[p], T2))
ok_ord = ordA['T'][0] % 48859 == 0 and ordA['T'][1] % 48859 == 0 and ordA['T'][2] % 48859 != 0 and ap[48859] == 96
print('ss own count:', len(ss), ss)
print('good ordinary odd p < 48,859 (incl. 16,231):', len(good_ord_odd), '| primes < 48,859:', sum(1 for p in P if p < 48859))
print('certified ss rows:', sorted(rows), 'nsrc', {p: len(rows[p]['src']) for p in sorted(rows)})
print('a_16231 =', ap[16231], '| a_48859 =', ap[48859], '| bad:', bad)
lines = ['/-! Data for B28Cert.lean, written by research/millennium/bsd/full/code/b28_table.py (generated, do not edit). -/',
         'namespace QV.BSD.Sha389', '', '/-- (p, T_2 mod p, r0 = first coordinate of Reg_gamma mod p) at the 17 odd supersingular p < 48,859. -/',
         'def ssData : List (Nat × Nat × Nat) := [']
lines.append(',\n'.join(f'  ({p}, {next(iter(rows[p]["vals"]))[0]}, {next(iter(rows[p]["vals"]))[1]})' for p in sorted(rows)) + ']')
lines += ['', '/-- (p, a_p, T_0, T_1, T_2) at the ordinary p = 48,859. -/',
          f'def ordData : Nat × Nat × Nat × Nat × Nat := (48859, 96, {ordA["T"][0]}, {ordA["T"][1]}, {ordA["T"][2]})', '',
          f'/-- the odd supersingular primes < 48,859 by the table builder\'s own numpy point count. -/',
          f'def ssOwnCount : List Nat := {ss}', '', 'end QV.BSD.Sha389', '']
open(F + '/full/lean/B28Data.lean', 'w').write('\n'.join(lines))
verdict = 'PASS' if (not bad and ss == sorted(rows) and len(ss) == 17 and len(good_ord_odd) == 5005 and ok_ord) else 'FAIL'
print(f'RESULT B28-TABLE ss={len(rows)} ord48859={ok_ord} own_ss_match={ss == sorted(rows)} sw_count_5005={len(good_ord_odd) == 5005} VERDICT {verdict}')
