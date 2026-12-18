# REFEREE B-II.11 + B-II.13 (fresh, adversarial; 16 Dec 2026 02:50-03:08 +0400, `date` checked)

Claims: claims/2026-12-16-b2-11-fast-pipeline.md (fast queue + REFEREE_B210 fixes) and claims/2026-12-16-b2-13-tally-rules.md
(code/b213_tally.py, code/b213_ss2_check.py). Referee wrote neither and did not referee B-II.10/B-II.12/B-II.8. No edits to claims,
code or runs; the live fastq_main and ss2_main runs were only read. Own files (scratchpad, not in repo):
/private/tmp/claude-501/s/451393523677/scratchpad/chk_b213_recount.py, chkA (program A compiled from code/sha389_A.c).

## VERDICT: ACCEPT WITH FIXES (fixes are hardening; none changes a counted prime).
The tally's output MAY be reported as certified (tier 5, internal referee), in the form of section 3 below, provided the coordinator
re-runs the tally at report time (the queues are live) and the printed VERDICT is PASS.

## (1) Fast checker vs Theorem 1 (claims/2026-11-25-sha389-certificate.md)
Theorem 1 hypotheses: p >= 5, p != 389, good ordinary (a_p != 0 mod p), T_2(p) != 0 mod p, T_j as defined there (level p^2,
s(a) == -q_p(a), binom(s, j) mod p). code/b210_fastq_check.py (sha cce3579b34738334, = tally pin) enforces each:
- prime, p >= 5, p != 389 (only bad prime); own a_p = -sum chi(1 + 4f(x)) (Euler criterion; correct count for p odd); a_p % p != 0.
- T_2 = field 4 (h[3]) of H, required != 0 mod p; H fields 1-4 == G fields 1-4 (string equality); exactsum field "0" in BOTH (fix 2).
- every complete record of p: any H!=G / EXACTSUM!=0 / T2=0 / SUPERSINGULAR verdict, or two different T vectors, un-counts p.
- pins: hard-coded PIN dict re-hashed against current H.c, G.c, A table (abort on change) and every START line must carry all three;
  current files = a2475bceaeedb0c5 / 13862a420a15bf15 / 24456581e1b48b3c (checked), fastq_main START line carries them.
T_j as in Theorem 1: H uses s(a0 + jp) = s0(a0) + j/a0 (mod p) (correct: (a0 + jp)^(p-1) == a0^(p-1)(1 - jp/a0) mod p^2), G uses
s(g^e) = e s(g), g a generator of (Z/p^2)^x (g + p if g^(p-1) == 1 mod p^2); both sum one of each +-a (s(-1) = 0) and double;
binom(s,2) = s(s-1)/2, binom(s,3) = s(s-1)(s-2)/6 mod p; scaling 2/D is a unit (D = 1), so T_2 != 0 is unaffected.
Overflow (p <= 99,991, m = p^2 < 1.0e10 < 2^34): H: u, v, U, V, a < m; q_k < Q = p/4 so q_(k-1) V0 < Q^2 < m (no underflow in U);
xs = S0 + j I0 < p^2/2 + p, double-quotient with +-1 correction exact (< 2^53); all products in the T loop < p^2 < 2^64; pw in u128.
G: cur * g < g m < 2^63 (the u128 path otherwise); 2 NUM + DEN < 3m; b DEN <= NUM + DEN/2. Recursion depth ~ log_phi(Q) < 30.
H checks its leaf count = p(p-1)/2. Both bounds hold to p ~ 4e9 (p^2 < 2^64); the programs refuse p > 3e6. No overflow below 99,991.
REFEREE_B210 fix 1 verified in runs/queue_20261215/run_queue.zsh: ABMAX = 65521, abfilter applied to every batch AND ss line before
any program runs. Fix 2 in checker (verdict EXACTSUM!=0, reds include exactsum 2 both and -4 on G). Fix 3 wording: not re-read.
Independent recompute with the OLD program A (code/sha389_A.c, own build, p <= 65,521 so no overflow):
- p = 49,031: A "49031 0 0 9195 44381 0 116.8" == fastq record H = G = [0,0,9195,44381], exactsum 0. EQUAL.
- p = 48,869: A "48869 0 0 40124 22686 0 115.0" == fastq record H = G = [0,0,40124,22686], exactsum 0. EQUAL. (A first run killed by
  the 280 s wall alarm under nice 10 at load ~100; re-run at nice 0, 115 s CPU.)
Own a_p: a_49031, a_48869 != 0 mod p (both certified ordinary in the recount below).

## (2) Tally (code/b213_tally.py, sha 564fe57783db4404) - own recount
Ran the tally (read-only, 39 s, 49 MB) at 02:5x with --red: "certified=5048 (C1=5024 C2=18 C3=6) smallest_uncertified_other_than_16231
=49069 STATEMENT='every prime p <= 49057 except 16231' red=OK VERDICT PASS"; jsonl line counts identical before and after (18 / 6).
Own independent recount (chk_b213_recount.py: own trial-division primes, a FOURTH a_p method = Legendre by discrete-log parity from a
primitive root, own record parse, own rules, same jsonl lines): C1 = 5024 (pins ef2544d9950d6ca5 / 267937f21395a216 / df61d55b6a9490d8,
table.log VERDICT PASS, lean exit=0), C2 = 18 (48,869 .. 49,057, all fastq records, none refused), C3 = 6 (58,631 61,751 62,801 65,003
66,571 66,851; D_A = D_B, r0 = 4D != 0, a_p = 0 = p + 1 - m, H = G, exactsum 0, T_2 != 0, START pins incl. D_A.py e3dfd00e3292a0b5,
D_B.c 5f91ebcc6f52a59f). Own supersingular set in (48,859, 99,991] = the 11-prime ss list; fastq queue = 4,555 ord + 1 anomalous,
no supersingular prime in it; partition exact. Own set == tally's written set (equal=True, 5,048 primes).
Class mapping: C1 = REFEREE_B28 consolidation (SW Thm 12.3 + Theorems 1/2 two programs + Lean), C2 = Theorem 1 (H, G), C3 =
Theorem 2 with Lemma SS-FQ (H, G, D_A, D_B; p >= 7). No prime counts on one program: C2 needs H = G, C3 needs H = G and D_A = D_B.
Reds: tally R1-R5 all DROPPED (ok). Own reds all caught: resumed record with G's T_2 + 1; exactsum 2; T_2 = 0; forged 16,231;
supersingular 58,631 offered as an ordinary record; ss D_B + 1; ss D = 0.
Un-counting: a later bad complete record makes the fastq checker return a non-CERT verdict and own_fq return False (tested R1).

## (3) Certified statement now (03:0x +0400, records as of 18 fastq / 6 ss2 lines)
Sha(389a1)[p^oo] = 0 for every prime p <= 49,057 except p = 16,231, and also for the supersingular primes 58,631, 61,751, 62,801,
65,003, 66,571, 66,851. (5,048 primes; tier 5; internal referees only; NOT: Sha finite, #Sha = 1, or any prime not listed.)
The number grows as the live queues run; report only what a fresh tally run prints with VERDICT PASS.

## Fixes
F1 (hardening, required before the next report cycle): C3 sources are pinned only "START line == current file", not to fixed values;
hard-pin D_A.py e3dfd00e3292a0b5 and D_B.c 5f91ebcc6f52a59f (and H/G/table) in b213_ss2_check.py or the tally, as b210_fastq_check.py
does. (Today the files are unchanged since commit a1a4210428 02:27, which REFEREE_B212 read; git status clean.)
F2 (note): b213_ss2_check.py RECORDS-DIFFER key omits G's T; a second record with only G different passes that checker. The tally's
own_ss catches it (every complete record H = G), so the tally is sound; fix the checker for stand-alone use.
F3 (wording): claim B-II.13 sec. 0 writes Theorem 1 as "T_0 = T_1 = 0, T_2 != 0"; Theorem 1 needs only T_2 != 0 (T_0 = T_1 = 0 is a
sanity check). The tally does not require T_0 = T_1 = 0 for C2, which is correct.
F4 (wording): claim B-II.13 sec. 2 numbers (5,038; 49,003) are a 02:41 snapshot; state them as such.
