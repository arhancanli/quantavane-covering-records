"""b210_fastq_check.py (BSD lane, full line, step B-II.10, 16 Dec 2026). Strict checker for runs/b210_20261216/fast_queue.zsh.
A prime p is CERTIFIED (Theorem 1 of claims/2026-11-25-sha389-certificate.md, fast pair of claims/2026-12-16-b2-10-fast-theta.md) iff
  p prime, 5 <= p, p != 389; a_p(389a1) != 0 (mod p) by this file's OWN point count (no PARI); H and G printed the same
  four numbers T_0..T_3; both printed exactsum = 0 (REFEREE_B210 fix 2, B-II.11); and T_2 != 0 (mod p).
  B-II.11 also: several records of one prime (resumed runs): CERT iff some record is CERT and no complete record of p is
  H!=G / EXACTSUM!=0 / T2=0 / a different T; every START line of OUTDIR/fastq.log must carry the pinned sha256 prefixes of
  b210_fast_H.c, b210_fast_G.c and the A table (PIN below = the refereed REFEREE_B210 sources), else nothing is certified.
Usage: python -I code/b210_fastq_check.py OUTDIR [OUTDIR2 ...] [--write FILE]   -> RESULT line (red controls run first);
  --write FILE writes the certified primes, one per line, ascending."""
import sys, json, re, hashlib, os, numpy as np
FULL = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PIN = {"code/b210_fast_H.c": "a2475bceaeedb0c5", "code/b210_fast_G.c": "13862a420a15bf15",
       "runs/sha389_20261125/sha389_A_table.txt": "24456581e1b48b3c"}
def isprime(n):
    if n < 2: return False
    i = 2
    while i * i <= n:
        if n % i == 0: return False
        i += 1
    return True
def ap(p):                                   # E: y^2 + y = x^3 + x^2 - 2x;  #solutions in y = 1 + (disc | p), disc = 1 + 4 f(x)
    x = np.arange(p, dtype=np.int64); f = (x * x % p * x + x * x - 2 * x) % p; d = (1 + 4 * f) % p
    e, b, r = (p - 1) // 2, d.copy(), np.ones(p, dtype=np.int64)
    while e:
        if e & 1: r = r * b % p
        b = b * b % p; e >>= 1
    leg = np.where(d == 0, 0, np.where(r == 1, 1, -1))
    return int(-leg.sum())
def verdict(rec):
    p = rec["p"]; h = rec["H"].split(); g = rec["G"].split()
    if not (isprime(p) and p >= 5 and p != 389): return "BAD-P"
    if len(h) != 7 or len(g) != 7 or h[0] != str(p) or g[0] != str(p): return "NO-OUTPUT"
    if h[1:5] != g[1:5]: return "H!=G"
    if h[5] != "0" or g[5] != "0": return "EXACTSUM!=0"
    a = ap(p)
    if a % p == 0: return "SUPERSINGULAR(Theorem 2)"
    return "CERT" if int(h[3]) % p != 0 else "T2=0(exception)"
assert ap(5) == -3 and ap(7) == -5 and ap(11) == -4 and ap(101) == -4
reds = [{"p": 101, "H": "101 0 0 0 92 0 0", "G": "101 0 0 0 92 0 0"}, {"p": 101, "H": "101 0 0 12 92 0 0", "G": "101 0 0 13 92 0 0"},
        {"p": 391, "H": "391 0 0 1 1 0 0", "G": "391 0 0 1 1 0 0"}, {"p": 101, "H": "", "G": "101 0 0 12 92 0 0"},
        {"p": 101, "H": "101 0 0 12 92 2 0", "G": "101 0 0 12 92 2 0"}, {"p": 101, "H": "101 0 0 12 92 0 0", "G": "101 0 0 12 92 -4 0"}]
rv = [verdict(r) for r in reds]; assert "CERT" not in rv, rv
ok = verdict({"p": 101, "H": "101 0 0 12 92 0 0", "G": "101 0 0 12 92 0 0"}); assert ok == "CERT", ok
for f, h16 in PIN.items():
    got = hashlib.sha256(open(os.path.join(FULL, f), "rb").read()).hexdigest()[:16]
    assert got == h16, f"source {f} changed: {got} != pinned {h16}"
args = sys.argv[1:]; wf = None
if "--write" in args: k = args.index("--write"); wf = args[k + 1]; args = args[:k] + args[k + 2:]
recs, unpinned = {}, []
for d in args:
    for l in open(d + "/fastq.log"):
        if l.startswith("START") and not all(h16 in l for h16 in PIN.values()): unpinned.append(d)
    for l in open(d + "/fastq.jsonl"):
        r = json.loads(l); recs.setdefault(r["p"], []).append(r)
def agg(rs):
    vs = [verdict(r) for r in rs]; full = [tuple(r["H"].split()[1:5]) for r, v in zip(rs, vs) if v != "NO-OUTPUT"]
    bad = [v for v in vs if v not in ("CERT", "NO-OUTPUT")]
    if bad: return bad[0]
    if len(set(full)) > 1: return "RECORDS-DIFFER"
    return "CERT" if "CERT" in vs else "NO-OUTPUT"
out = {p: agg(rs) for p, rs in recs.items()}
if unpinned: out = {p: ("UNPINNED" if v == "CERT" else v) for p, v in out.items()}
c = sorted(p for p, v in out.items() if v == "CERT"); ex = sorted(p for p, v in out.items() if v != "CERT")
if wf:
    with open(wf, "w") as fh: fh.write("".join(f"{p}\n" for p in c))
print(f"RESULT B210-FASTQ records={sum(map(len, recs.values()))} primes={len(out)} certified={len(c)} range=[{c[0] if c else '-'}, {c[-1] if c else '-'}] "
      f"not_certified={[(p, out[p]) for p in ex][:20]} unpinned={sorted(set(unpinned))} reds={rv}" + (f" written={wf}" if wf else ""))
