# Claim (16 Dec 2026, D1 BSD, route B-II, step B-II.11): fast certification pipeline for Sha(389a1)[p^oo] = 0, 48,859 < p < 100,000

Status: ENGINEERING claim (pipeline + counting rule), PENDING fresh referee. No new prime is certified by this file; primes
count only when the coordinator's detached run has produced records and the checker lists them (rule below).

## 1. Statement (the exact rule for when a prime counts)
A prime p is CERTIFIED (Sha(389a1)[p^oo] = 0) by this pipeline iff it appears in OUTD/certified_primes.txt written by
`code/b210_fastq_check.py` over the run folder(s) OUTD of `runs/b210_20261216/fast_queue.zsh`, which holds iff ALL of:
1. p prime, p >= 5, p != 389 (389 is the only bad prime of 389a1).
2. a_p(389a1) != 0 (mod p), by the checker's OWN point count (no PARI): p good ordinary. Anomalous p are allowed (Theorem 1).
3. Some record of p in OUTD/fastq.jsonl has COMPLETE outputs of both programs H (code/b210_fast_H.c) and G (code/b210_fast_G.c):
   seven fields each, first field = p; the four numbers T_0..T_3 of H equal those of G; both exactsum fields are 0
   (REFEREE_B210 fix 2; exactsum = 2 * (exact integer sum of the modular-symbol values), 0 for every p since L(E,1) = 0);
   and T_2 != 0 (mod p).
4. No complete record of p (resumed runs) disagrees: any H!=G, exactsum != 0, T_2 = 0 record or two different T vectors
   => p is not certified.
5. Every START line of OUTD/fastq.log carries the pinned sha256 prefixes of b210_fast_H.c (a2475bceaeedb0c5),
   b210_fast_G.c (13862a420a15bf15) and runs/sha389_20261125/sha389_A_table.txt (24456581e1b48b3c), and the checker
   re-hashes the current files against the same pins (abort on change). These are the sources read by REFEREE_B210.
Then Sha(E/Q)[p^oo] = 0 by Theorem 1 of claims/2026-11-25-sha389-certificate.md (refereed 25 Nov 2026: good ordinary
p >= 5, p != 389, T_2(p) != 0 mod p => Sha[p^oo] = 0; uses Kato, not Skinner-Urban), with T_j(p) computed exactly by H and
by G (Lemmas 1-5 of claims/2026-12-16-b2-10-fast-theta.md; REFEREE_B210.md: ACCEPT WITH FIXES, G and H independent, so
G = H is the two-program check; no overflow for p <= 10^6).

## 2. Fixes of REFEREE_B210 applied (B-II.11)
- Fix 1: runs/queue_20261215/run_queue.zsh, function abfilter (before any program runs): every p > 65,521 in a batch or ss
  line is REFUSED with an ERROR line and never gets a record. Red: queue {ss 70001, ord 65537, ord 99991, ord 65521} with
  LOAD_MAX=0 -> ERROR lines for 70001, 65537, 99991; 65521 kept (reached the load gate); no record made.
- Fix 2: b210_fastq_check.py verdict EXACTSUM!=0 for either program; built-in reds now 6 (incl. exactsum 2 on both and
  -4 on G only). File red (scratchpad): records exactsum 2 -> EXACTSUM!=0; G T_3 differs -> H!=G; two complete records
  with different T -> RECORDS-DIFFER; TIMEOUT record + good record -> CERT; changed START sha -> UNPINNED (0 certified).
- Fix 3: claim B-II.10 Lemma 5 now reads "m = p^2 > Q > every node denominator"; Section 4 now states that A/B errors are
  correlated and that run_queue refuses p > 65,521.

## 3. Queue
runs/b210_20261216/fastq_queue.txt: every ord/anomalous prime 48,859 < p < 100,000 of runs/queue_20261215/queue_frontier.txt
(4,556 primes, 48,869 .. 99,991, one anomalous: 78,787), ascending p = cheapest first. sum p^2 = 2.606e13; at 2.9e-8 s/p^2
(H + G, load ~90) about 210 CPU-h for ONE process (~9 days); SHARD=k/n runs every n-th prime (one OUTD per shard).
NOT in this queue: the 11 supersingular primes 58631 61751 62801 65003 66571 66851 75431 79979 88651 90227 94343 (Theorem 2
needs the p-adic regulator; A/B refuse p > 65,521, so 66571 .. 94343 need a new program), and any prime the checker
returns as T2=0 (Theorem 1 exception; level p^3 as for 16,231).
16,231: at level p^2 T_2(16231) = 0 (the known exception), so H and G cannot certify it; only a level-p^3 version could
(not built, not refereed). The running local A run (runs/local_16231) is untouched.

## 4. Re-run (both programs + checker)
Smoke (foreground, done 16 Dec): cd runs/b210_20261216 && zsh fast_queue.zsh fastq_smoke_queue.txt fastq_smoke
Main (coordinator, detached): cd runs/b210_20261216 && nohup zsh fast_queue.zsh fastq_queue.txt fastq_main >/dev/null 2>&1 &!
Checker alone: ~/quantavane-engine/.venv/bin/python -I code/b210_fastq_check.py runs/b210_20261216/fastq_main --write <file>
The queue runs H then G per prime (one child at a time, nice 10, memguard 800 MB, TMO 3600 s, gates load < 120,
free memory >= 50%, disk >= 3 GB, STOP file), appends one jsonl record and one RESULT line per prime, and at the end runs the
checker, which writes OUTD/certified_primes.txt. A later referee checks: the START shas, the checker RESULT line, and
re-runs the checker (seconds); spot re-runs of H/G at any p reproduce a record exactly.
