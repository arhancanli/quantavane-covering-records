"""b214_ss2_check.py (D1 step B-II.14, 16 Dec 2026; = b213_ss2_check.py + REFEREE_B213 F1: sources HARD-PINNED to fixed sha256
prefixes (PIN below; a changed file is FAIL even if the START line matches it); F2: the RECORDS-DIFFER key now includes G's T and both
exactsums (a second record differing only in G un-certifies p). Red controls added: dupG, hardpin.)
Original header: b213_ss2_check.py (D1 step B-II.13, 16 Dec 2026; = b212_ss2_check.py with REFEREE_B212 fix 2: p >= 7, the hypothesis of Lemma SS-FQ). Strict checker for Theorem 2 (claims/2026-11-25-sha389-certificate.md) at
supersingular p with the MEMORY-LIGHT pipeline of runs/ss2_20261216/run_ss2.zsh: T_j from the fast pair H, G (code/b210_fast_{H,G}.c,
claim B-II.10) and r0 = 4 D(p) mod p from the pair DA (code/b212_D_A.py), DB (code/b212_D_B.c) (claim B-II.12, Lemma SS-FQ).
Per prime ALL must hold, else FAIL (missing/killed output: INCOMPLETE):
  p prime >= 7, != 389; a_p recomputed HERE (pure Python Euler criterion) == 0; H and G lines 'p T0 T1 T2 T3 exactsum secs' with
  T equal, exactsum 0 in both, T0 = T1 = 0, T2 != 0; DA 'p a_p m h1 h2 h3 D r0' and DB 'p a_p m D r0' with a_p = 0, m = p + 1,
  D equal, r0 == 4 D mod p in both (recomputed), r0 != 0; S = T2 / r0 mod p recomputed (!= 0; reported, S = 2 expected);
  every complete attempt for p identical (RECORDS-DIFFER); sources PINNED: sha256 prefixes in every START line of ss2.log equal
  the current files; --prior DIR: any program-A/B record (sha389_[AB].jsonl) for p has the same T (and r0 if present).
Usage: python -I code/b214_ss2_check.py OUTDIR [--prior DIR] [--write FILE] [--red]   Last line RESULT."""
import sys, os, re, json, glob, hashlib, shutil, tempfile
FULL = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = ["code/b210_fast_H.c", "code/b210_fast_G.c", "runs/sha389_20261125/sha389_A_table.txt", "code/b212_D_A.py", "code/b212_D_B.c"]
PIN = dict(zip(SRC, ["a2475bceaeedb0c5", "13862a420a15bf15", "24456581e1b48b3c", "e3dfd00e3292a0b5", "5f91ebcc6f52a59f"]))  # F1 (REFEREE_B213 values)
def sha(f): return hashlib.sha256(open(os.path.join(FULL, f), "rb").read()).hexdigest()[:16]
def isprime(n): return n > 1 and all(n % d for d in range(2, int(n ** 0.5) + 1))
def ap(p):
    e = (p - 1) // 2; s = 0
    for x in range(p):
        v = (4 * (x ** 3 + x * x - 2 * x) + 1) % p
        if v: s += 1 if pow(v, e, p) == 1 else -1
    return -s
def ints(s):
    try: return [int(float(t)) if "." in t else int(t) for t in s.split()]
    except Exception: return None
def check_p(p, recs, prior, apc):
    if not (isprime(p) and p >= 7 and p != 389): return "FAIL", "p not admissible (Lemma SS-FQ needs p >= 7)"
    if apc.setdefault(p, ap(p)) != 0: return "FAIL", f"own a_p {apc[p]} != 0"
    comp = []
    for r in recs:
        H, G, A, B = (ints(r.get(k, "")) for k in ("H", "G", "DA", "DB"))
        if not (H and G and A and B and len(H) == 7 and len(G) == 7 and len(A) == 8 and len(B) == 5): continue
        comp.append((tuple(H[:6]), tuple(G[:6]), tuple(A), tuple(B)))
    if not comp: return "INCOMPLETE", "no complete attempt"
    if len(set((h[1:6], g[1:6], a[1:], b[1:]) for h, g, a, b in comp)) > 1: return "FAIL", "RECORDS-DIFFER"
    H, G, A, B = comp[0]
    if H[0] != p or G[0] != p or A[0] != p or B[0] != p: return "FAIL", "p mismatch"
    if H[1:5] != G[1:5]: return "FAIL", f"H {H[1:5]} != G {G[1:5]}"
    if H[5] != 0 or G[5] != 0: return "FAIL", "exactsum != 0"
    T = H[1:5]
    if T[0] or T[1]: return "FAIL", "T0/T1 != 0"
    if T[2] % p == 0: return "FAIL", "T2 == 0"
    if not (A[1] == B[1] == 0 and A[2] == B[2] == p + 1): return "FAIL", f"a_p/m {A[1:3]} {B[1:3]}"
    if A[6] != B[3]: return "FAIL", f"DA D {A[6]} != DB D {B[3]}"
    r0 = 4 * A[6] % p
    if A[7] != r0 or B[4] != r0: return "FAIL", "r0 != 4D"
    if r0 == 0: return "FAIL", "r0 == 0 (regulator-Wieferich)"
    S = T[2] * pow(r0, -1, p) % p
    for d in prior:
        for fn in glob.glob(os.path.join(d, "**", "sha389_[AB].jsonl"), recursive=True):
            for l in open(fn):
                q = json.loads(l)
                if q.get("p") == p and (q["T"] != list(T) or q.get("Reg_gamma0_mod_p", r0) != r0): return "FAIL", f"prior {fn} disagrees"
    return "CERT", f"T={list(T)} D={A[6]} r0={r0} S={S}{'' if S == 2 else ' (S != 2: NOTE)'}"
assert check_p(5, [], [], {})[0] == "FAIL" and check_p(7, [], [], {})[0] == "FAIL"  # 5 refused (fix 2); a_7 = -5 != 0
def run(out, prior, quiet=False):
    log = open(os.path.join(out, "ss2.log")).read(); starts = re.findall(r"^START .*sha256=(.*)$", log, re.M)
    want = " ".join(PIN[f] for f in SRC); pinned = bool(starts) and all(s.strip() == want for s in starts) and all(sha(f) == PIN[f] for f in SRC)
    by = {}
    for l in open(os.path.join(out, "ss2.jsonl")):
        if l.strip(): q = json.loads(l); by.setdefault(q["p"], []).append(q)
    res = {}; apc = {}
    for p in sorted(by):
        v, why = check_p(p, by[p], prior, apc) if pinned else ("FAIL", "UNPINNED sources")
        res[p] = v
        if not quiet: print(f"p={p} {v} {why}")
    return res
def plant(out, how):
    t = tempfile.mkdtemp(prefix="b214red_"); r = os.path.join(t, "o"); shutil.copytree(out, r, ignore=shutil.ignore_patterns("bin", "tmp"))
    fn = os.path.join(r, "ss2.jsonl"); L = [json.loads(l) for l in open(fn) if l.strip()]; q = L[-1]; p = q["p"]
    def tok(k, i, f): t_ = q[k].split(); t_[i] = str(f(int(t_[i]))); q[k] = " ".join(t_)
    if how == "T2": tok("G", 3, lambda v: (v + 1) % p)
    if how == "D": tok("DB", 3, lambda v: (v + 1) % p)
    if how == "ap": tok("DA", 1, lambda v: 2)
    if how == "exact": tok("H", 5, lambda v: 1)
    if how == "drop": q["DB"] = "MEMGUARD"
    if how == "T2zero": tok("H", 3, lambda v: 0); tok("G", 3, lambda v: 0)
    if how == "Dzero": tok("DA", 6, lambda v: 0); tok("DA", 7, lambda v: 0); tok("DB", 3, lambda v: 0); tok("DB", 4, lambda v: 0)
    if how == "dupG": q2 = dict(q); L.append(q2); g_ = q2["G"].split(); g_[3] = str((int(g_[3]) + 1) % p); q2["G"] = " ".join(g_)  # F2
    open(fn, "w").write("".join(json.dumps(x) + "\n" for x in L))
    if how == "pin": lf = os.path.join(r, "ss2.log"); s = open(lf).read(); open(lf, "w").write(re.sub(r"sha256=(\w)", lambda m: "sha256=" + ("0" if m.group(1) != "0" else "1"), s, count=1))
    return t, r, p
if __name__ == "__main__":
    a = sys.argv[1:]; out = a[0]; prior = [a[i + 1] for i, x in enumerate(a) if x == "--prior"]
    res = run(out, prior); redok = None
    if "--red" in a:
        exp = {"T2": "FAIL", "D": "FAIL", "ap": "FAIL", "exact": "FAIL", "drop": "INCOMPLETE", "T2zero": "FAIL", "Dzero": "FAIL", "pin": "FAIL", "dupG": "FAIL"}; redok = True
        for how, w in exp.items():
            t, r, p = plant(out, how); got = run(r, prior, quiet=True)[p]; shutil.rmtree(t)
            print(f"RED {how} at p={p}: {got} (want {w})"); redok &= got == w
        sv = PIN[SRC[3]]; PIN[SRC[3]] = "0" * 16; got = run(out, prior, quiet=True); PIN[SRC[3]] = sv  # F1 red: hard pin moved
        hp = all(x == "FAIL" for x in got.values()) and bool(got); print(f"RED hardpin (D_A pin changed): all FAIL={hp} (want True)"); redok &= hp
    v = "FAIL" if "FAIL" in res.values() else "INCOMPLETE" if "INCOMPLETE" in res.values() else "PASS"
    if redok is False: v = "FAIL(red controls)"
    cert = [p for p, x in res.items() if x == "CERT"]
    if "--write" in a and v != "FAIL(red controls)": open(a[a.index("--write") + 1], "w").write("".join(f"{p}\n" for p in cert))
    print(f"RESULT SS2-THM2 VERDICT {v} certified={cert}" + ("" if redok is None else f" red_controls={'OK' if redok else 'BAD'}"))
