"""b214_tally.py (D1 BSD, step B-II.14, 16 Dec 2026) = b213_tally.py + REFEREE_B213 F1/F2: C3 uses code/b214_ss2_check.py (hard pins,
G in the RECORDS-DIFFER key); the tally itself hard-pins H.c, G.c, A table, D_A.py, D_B.c (SRCPIN; any change -> C2 = C3 = empty);
red R6 (second ss2 record differing only in G) added; isolated certified primes above X are printed (ISOLATED=...).
Original header: b213_tally.py (D1 BSD, route B-II, step B-II.13, 16 Dec 2026). READ-ONLY tally of every certification record for
Sha(389a1)[p^oo] = 0, prime by prime. Rules: claims/2026-12-16-b2-13-tally-rules.md. A prime counts iff exactly one of:
  C1 (p <= 48,859, p != 16,231): refereed consolidation B-II.8 (REFEREE_B28 ACCEPT WITH FIXES): pinned lean/B28Data.lean,
     lean/B28Cert.lean, code/b28_table.py; runs/b28_20261216/table.log RESULT ... VERDICT PASS; lean/b28_lean.log RESULT lean
     exit=0; re-checked HERE: own a_p (square-root count, a third a_p code) gives exactly the 17 ssData primes as supersingular,
     2 r0 == T_2 != 0 at each, 5,005 good ordinary primes < 48,859 (incl. 16,231), ordData 48,859 a_p = 96, T_2 != 0.
  C2 (ordinary, fastq): code/b210_fastq_check.py (pinned) prints CERT for p (claim B-II.11 rules, REFEREE_B210) AND this file's
     own re-check: p in runs/b210_20261216/fastq_queue.txt, p > 48,859, own a_p != 0 mod p, every complete record H = G (T),
     exactsum 0 in both, all complete records the same T, T_2 != 0 mod p.
  C3 (supersingular, ss2): code/b213_ss2_check.py (pinned; REFEREE_B212 fix 2) prints CERT for p (claim B-II.12) AND own re-check:
     p in runs/ss2_20261216/ss_primes_48859_100000.txt, own a_p == 0, H = G, exactsum 0, T_2 != 0, D_A = D_B, 4 D != 0 mod p.
Live outputs are SNAPSHOTTED (complete JSON lines only) before the checkers run; nothing in runs/ is written.
Also checked: every prime in (48,859, 99,991] lies in exactly one of the two queues, the ss queue = own supersingular set there.
Usage: python -I code/b214_tally.py [--red] [--write FILE]   -> last line RESULT B213-TALLY ..."""
import sys, os, re, json, hashlib, subprocess, tempfile, shutil
import numpy as np
FULL = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
J = lambda *a: os.path.join(FULL, *a)
PIN = {"code/b28_table.py": "df61d55b6a9490d8", "lean/B28Data.lean": "ef2544d9950d6ca5", "lean/B28Cert.lean": "267937f21395a216",
       "code/b210_fastq_check.py": "cce3579b34738334", "code/b214_ss2_check.py": "094864fba0f4b32b"}
SRCPIN = {"code/b210_fast_H.c": "a2475bceaeedb0c5", "code/b210_fast_G.c": "13862a420a15bf15", "runs/sha389_20261125/sha389_A_table.txt": "24456581e1b48b3c",
          "code/b212_D_A.py": "e3dfd00e3292a0b5", "code/b212_D_B.c": "5f91ebcc6f52a59f"}
BOUND, EXC, TOP = 48859, 16231, 99991
FQ_DIR, FQ_Q = J("runs/b210_20261216/fastq_main"), J("runs/b210_20261216/fastq_queue.txt")
SS_DIR, SS_Q = J("runs/ss2_20261216/ss2_main"), J("runs/ss2_20261216/ss_primes_48859_100000.txt")
def sha(f): return hashlib.sha256(open(f, "rb").read()).hexdigest()[:16]
def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return [int(x) for x in np.nonzero(s)[0]]
def ap(p):   # third a_p code: #E(F_p) = 1 + sum_x #{s : s^2 = 1 + 4 f(x)}  ((2y+1)^2 = 4f+1, p odd), a_p = p + 1 - #E
    s = np.arange(p, dtype=np.int64); nroot = np.bincount(s * s % p, minlength=p)
    x = s; d = (4 * ((x * x % p * x + x * x - 2 * x) % p) + 1) % p
    return int(p - nroot[d].sum())
assert [ap(q) for q in (3, 5, 7, 11, 101)] == [-2, -3, -5, -4, -4] and ap(16231) == 128 and ap(48859) == 96
APC = {}
def A(p): return APC.setdefault(p, ap(p))
def ints(s):
    try: return [int(float(t)) if "." in t else int(t) for t in s.split()]
    except Exception: return None
def class1(b28data):
    why = []
    for f, h in PIN.items():
        if f.startswith(("code/b28", "lean/")) and sha(b28data if f == "lean/B28Data.lean" else J(f)) != h: why.append(f"unpinned {f}")
    res = [l for l in open(J("runs/b28_20261216/table.log")) if l.startswith("RESULT")]
    if not (res and "VERDICT PASS" in res[-1]): why.append("table.log not PASS")
    if "RESULT lean exit=0" not in open(J("lean/b28_lean.log")).read(): why.append("lean log not exit=0")
    txt = open(b28data).read()
    ssblk = re.search(r"def ssData[^\[]*\[(.*?)\]", txt, re.S).group(1)
    ss = [tuple(map(int, t)) for t in re.findall(r"\((\d+),\s*(\d+),\s*(\d+)\)", ssblk)]
    od = tuple(map(int, re.search(r"def ordData[^=]*:=\s*\(([^)]*)\)", txt).group(1).split(",")))
    for p, t2, r0 in ss:
        if not (t2 % p and r0 % p and (2 * r0 - t2) % p == 0): why.append(f"ss row {p} bad")
    P = [p for p in primes_upto(BOUND) if p not in (2, 389)]
    own_ss = [p for p in P if A(p) % p == 0]; own_ord = [p for p in P if A(p) % p != 0 and p < BOUND]
    if own_ss != [p for p, _, _ in ss]: why.append("ss list != own a_p")
    if len(own_ord) != 5005 or EXC not in own_ord: why.append(f"ordinary count {len(own_ord)} != 5005")
    if not (od[0] == BOUND and od[1] == A(BOUND) and od[2] == od[3] == 0 and od[4] % BOUND): why.append("ordData bad")
    cert = set([2, 389] + own_ss + [p for p in own_ord if p != EXC] + [BOUND])
    return (set() if why else cert), why
def snapshot(src, names, tmp, tag):
    d = os.path.join(tmp, tag); os.makedirs(d)
    for n in names:
        s = open(os.path.join(src, n)).read()
        if n.endswith(".jsonl"):
            keep = []
            for l in s.splitlines(True):
                try:
                    if l.endswith("\n"): json.loads(l); keep.append(l)
                except Exception: pass
            s = "".join(keep)
        open(os.path.join(d, n), "w").write(s)
    return d
def run_checker(script, outdir, tmp, tag):
    if sha(J(script)) != PIN[script]: return set(), f"unpinned {script}"
    wf = os.path.join(tmp, tag + ".cert")
    r = subprocess.run([sys.executable, "-I", J(script), outdir, "--write", wf], capture_output=True, text=True, timeout=400)
    last = (r.stdout.strip().splitlines() or [""])[-1]
    if r.returncode != 0 or not last.startswith("RESULT") or not os.path.exists(wf): return set(), f"checker rc={r.returncode} {last[:120]}"
    return set(int(x) for x in open(wf).read().split()), last[:160]
def recs(d, fn):
    by = {}
    for l in open(os.path.join(d, fn)): q = json.loads(l); by.setdefault(q["p"], []).append(q)
    return by
def own_fq(p, rs, queue):
    if p not in queue or p <= BOUND or A(p) % p == 0: return False
    Ts = set()
    for r in rs:
        h, g = ints(r.get("H", "")), ints(r.get("G", ""))
        if not (h and g and len(h) == 7 and len(g) == 7): continue
        if h[0] != p or g[0] != p or h[1:5] != g[1:5] or h[5] or g[5]: return False
        Ts.add(tuple(h[1:5]))
    return len(Ts) == 1 and list(Ts)[0][2] % p != 0
def own_ss(p, rs, queue):
    if p not in queue or p <= BOUND or p < 7 or A(p) % p != 0: return False
    Ts = set()
    for r in rs:
        h, g, a, b = (ints(r.get(k, "")) for k in ("H", "G", "DA", "DB"))
        if not (h and g and a and b and len(h) == 7 and len(g) == 7 and len(a) == 8 and len(b) == 5): continue
        if h[1:5] != g[1:5] or h[5] or g[5] or a[6] != b[3] or (4 * a[6]) % p == 0: return False
        Ts.add((tuple(h[1:5]), a[6]))
    return len(Ts) == 1 and list(Ts)[0][0][2] % p != 0
def tally(fq_src, ss_src, b28data, tmp, mutate=None):
    fq = snapshot(fq_src, ["fastq.log", "fastq.jsonl"], tmp, "fq"); ss = snapshot(ss_src, ["ss2.log", "ss2.jsonl"], tmp, "ss")
    if mutate: mutate(fq, ss)
    c1, why1 = class1(b28data)
    qf = set(int(l.split()[-1]) for l in open(FQ_Q) if l.strip()); qs = set(int(x) for x in open(SS_Q).read().split())
    k2, m2 = run_checker("code/b210_fastq_check.py", fq, tmp, "fq"); R2 = recs(fq, "fastq.jsonl")
    c2 = {p for p in k2 if own_fq(p, R2.get(p, []), qf)}
    k3, m3 = run_checker("code/b214_ss2_check.py", ss, tmp, "ss"); R3 = recs(ss, "ss2.jsonl")
    c3 = {p for p in k3 if own_ss(p, R3.get(p, []), qs)}
    srcbad = [f for f, x in SRCPIN.items() if sha(J(f)) != x]
    if srcbad: c2, c3 = set(), set(); m3 = f"SOURCE PIN FAIL {srcbad}"
    return c1, c2, c3, dict(why1=why1, m2=m2, m3=m3, drop2=sorted(k2 - c2), drop3=sorted(k3 - c3), qf=qf, qs=qs)
def summary(c1, c2, c3, allp):
    cert = c1 | c2 | c3; unc = [p for p in allp if p not in cert]
    first = unc[0] if unc else None; nxt = next((p for p in unc if p != EXC), None)
    X = max([p for p in allp if nxt is None or p < nxt] or [0])
    return cert, unc, first, nxt, X
if __name__ == "__main__":
    a = sys.argv[1:]; allp = primes_upto(TOP)
    tmp = tempfile.mkdtemp(prefix="b213tally_")
    try:
        os.makedirs(os.path.join(tmp, "main")); c1, c2, c3, info = tally(FQ_DIR, SS_DIR, J("lean/B28Data.lean"), os.path.join(tmp, "main"))
        cert, unc, first, nxt, X = summary(c1, c2, c3, allp)
        mid = [p for p in allp if BOUND < p <= TOP]
        cov_bad = [p for p in mid if (p in info["qf"]) == (p in info["qs"])]
        ss_bad = [p for p in mid if (A(p) % p == 0) != (p in info["qs"])]
        extra = sorted((info["qf"] | info["qs"]) - set(mid))
        print(f"C1 (<= {BOUND}, B-II.8 refereed): {len(c1)} primes; problems={info['why1']}")
        print(f"C2 fastq: {len(c2)} primes {min(c2) if c2 else '-'}..{max(c2) if c2 else '-'}; checker: {info['m2']}; own-recheck dropped={info['drop2']}")
        print(f"C3 ss2: {len(c3)} primes {sorted(c3)}; checker: {info['m3']}; own-recheck dropped={info['drop3']}")
        print(f"overlaps: C1&C2={sorted(c1 & c2)} C1&C3={sorted(c1 & c3)} C2&C3={sorted(c2 & c3)}")
        print(f"queues: primes in ({BOUND},{TOP}] = {len(mid)}; in both/neither queue = {cov_bad[:5]}; ss-queue != own ss = {ss_bad[:5]}; outside range = {extra[:5]}")
        lab = lambda p: "EXCEPTION" if p == EXC else "fastq-pending" if p in info["qf"] else "ss2-pending" if p in info["qs"] else "NO-QUEUE"
        print("first uncertified: " + ", ".join(f"{p}({lab(p)})" for p in unc[:8]) + f" ... total uncertified <= {TOP}: {len(unc)}")
        ok = not info["why1"] and not cov_bad and not ss_bad and not extra and not info["drop2"] and not info["drop3"]
        if "--write" in a: open(a[a.index("--write") + 1], "w").write("".join(f"{p}\n" for p in sorted(cert)))
        redok = None
        if "--red" in a:
            def m_hg(fq, ss):   # R1: smallest fastq-certified prime gets G's T_2 + 1 in a second (resumed) record -> must drop
                L = [json.loads(l) for l in open(os.path.join(fq, "fastq.jsonl"))]; q = dict(next(r for r in L if r["p"] == min(c2)))
                g = q["G"].split(); g[3] = str((int(g[3]) + 1) % q["p"]); q["G"] = " ".join(g); q["attempt"] = 9
                open(os.path.join(fq, "fastq.jsonl"), "a").write(json.dumps(q) + "\n")
            def m_forge(fq, ss):   # R2: forged self-consistent record for 16,231 (checker alone would CERT it) -> own layer drops it
                open(os.path.join(fq, "fastq.jsonl"), "a").write(json.dumps({"p": EXC, "H": f"{EXC} 0 0 1 1 0 1", "G": f"{EXC} 0 0 1 1 0 1", "attempt": 1}) + "\n")
            def m_ssD(fq, ss):    # R3: last ss2 record with DB's D + 1 -> must drop
                L = [json.loads(l) for l in open(os.path.join(ss, "ss2.jsonl"))]; q = L[-1]
                b = q["DB"].split(); b[3] = str((int(b[3]) + 1) % q["p"]); q["DB"] = " ".join(b)
                open(os.path.join(ss, "ss2.jsonl"), "w").write("".join(json.dumps(x) + "\n" for x in L))
            def m_dupG(fq, ss):   # R6 (F2): second ss2 record for the last ss prime with only G's T_2 + 1 -> must drop
                L = [json.loads(l) for l in open(os.path.join(ss, "ss2.jsonl"))]; q = dict(L[-1])
                g = q["G"].split(); g[3] = str((int(g[3]) + 1) % q["p"]); q["G"] = " ".join(g)
                open(os.path.join(ss, "ss2.jsonl"), "a").write(json.dumps(q) + "\n")
            def m_pin(fq, ss):    # R4: fastq.log START line with a wrong source hash -> nothing from fastq counts
                f = os.path.join(fq, "fastq.log"); s = open(f).read(); open(f, "w").write(s.replace("a2475bceaeedb0c5", "a2475bceaeedb0c6"))
            b28bad = os.path.join(tmp, "B28Data_bad.lean")   # R5: tampered Lean data file (T_2 at 45,161 + 1) -> class C1 empty
            open(b28bad, "w").write(open(J("lean/B28Data.lean")).read().replace("(45161, 42247", "(45161, 42248"))
            lastss = max(c3) if c3 else None
            cases = [("R1 H!=G resumed record", m_hg, None, lambda r: min(c2) not in r[1]),
                     ("R2 forged record 16231", m_forge, None, lambda r: EXC not in (r[0] | r[1] | r[2])),
                     ("R3 ss2 D_B + 1", m_ssD, None, lambda r: lastss not in r[2]),
                     ("R4 fastq unpinned START", m_pin, None, lambda r: not r[1]),
                     ("R5 tampered B28Data", None, b28bad, lambda r: not r[0]),
                     ("R6 ss2 dup record, only G differs", m_dupG, None, lambda r: lastss not in r[2])]
            redok = True
            for i, (name, mut, b28, test) in enumerate(cases):
                d = os.path.join(tmp, f"red{i}"); os.makedirs(d)
                if (name.startswith(("R1",)) and not c2) or (name.startswith(("R3", "R6")) and not c3): print(f"RED {name}: SKIPPED (no record)"); redok = False; continue
                r = tally(FQ_DIR, SS_DIR, b28 or J("lean/B28Data.lean"), d, mut); good = test(r); redok &= good
                print(f"RED {name}: C1={len(r[0])} C2={len(r[1])} C3={len(r[2])} -> {'DROPPED (ok)' if good else 'NOT DROPPED (BAD)'}")
        v = "PASS" if ok and redok is not False else "FAIL"
        print(f"ISOLATED certified primes above X={X}: {sorted(p for p in cert if p > X)}")
        print(f"RESULT B214-TALLY certified={len(cert)} (C1={len(c1)} C2={len(c2)} C3={len(c3)}) smallest_uncertified={first} "
              f"smallest_uncertified_other_than_{EXC}={nxt} STATEMENT='every prime p <= {X} except {EXC}' "
              f"red={'-' if redok is None else 'OK' if redok else 'BAD'} VERDICT {v}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
