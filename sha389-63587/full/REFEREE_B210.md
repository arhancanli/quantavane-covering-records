# Fresh referee report, B-II.10 (D1 BSD, 389a1): fast programs F, G, H for T_0..T_3 of Theorem 1, 16 Dec 2026 01:36-01:58 +0400

Referee: fresh agent; did not write B-II.10 or any of A, B, F, G, H. No commits of their files, no edits to their files, no
queue started. Own scripts and binaries in the session scratchpad (/private/tmp/claude-501/s/451393523677/scratchpad):
chk_b210_run.py (phases build / sym / primes / hq / red / ubsan / new), chk_b210_bsign.py, chk_b210_ap.py, ovf.c.
Claim read: claims/2026-12-16-b2-10-fast-theta.md. Code read in full: code/b210_fast_{F,G,H}.c, code/sha389_{A,B}.c,
runs/b210_20261216/fast_queue.zsh, code/b210_fastq_check.py (verdict part).

## VERDICT: ACCEPT WITH FIXES. fast_queue.zsh (H + G, A's table) MAY certify new ordinary primes once fixes 1-2 are in.

## (1) Lemmas 1-5, line by line
- Lemma 1 (F, H state machine): correct. x_k = q_k/q_(k-1) = t_k + q_(k-2)/q_(k-1) = t_k + 1/x_(k-1) in P^1(F_389);
  consecutive q coprime so the point is defined; symbol (q_k : (-1)^(k-1) q_(k-1)) = ((-1)^(k-1) x_k : 1), oo -> (1:0).
  Code: nx() returns t (mod N) from x = oo, oo from x = 0 (INV[0] = N), PH[1][x] = phi[x] (k odd), PH[0][x] = phi[-x]
  (k even), PH[.][N] = phi[N]. Matches A's sym() (A computes the same index as q_k * (sign q_(k-1))^(-1) mod N).
- Lemma 2 (F rows): correct; (a0 + pj)^(p-1) == a0^(p-1) - p j a0^(p-2) (mod p^2), so s(a) == s0 + j/a0. F only reorders A's sum
  (exact i128 moments S_i, reduced once per row); binomial identities T_2 = (P_2 - P_1)/2, T_3 = (P_3 - 3P_2 + 2P_1)/6 are A's.
  Half range a0 <= (p-1)/2 picks exactly one of +-a (since -a = (p - a0) + p(p-1-j)).
- Lemma 3 (G generator): correct. -q_p is a homomorphism to Z/p, so s(g^e) == e s(g); g of order p(p-1) gives
  -1 = g^(p(p-1)/2) and {g^e, e < p(p-1)/2} is a set of representatives of units / +-1. g + p fixes the p-adic order
  ((g + p)^(p-1) == g^(p-1) - p g^(p-2) != 1 mod p^2). Bucket C[e mod p] is exact (int64).
- Lemma 4 (G nearest-integer CF): correct. Checked det_1 = eps_1 = -eps_1 det_0, det_k = -eps_k det_(k-1), the matrix
  [[p_k, det_k p_(k-1)], [q_k, det_k q_(k-1)]] has determinant det_k^2 = 1 and maps 0 -> p_(k-1)/q_(k-1), oo -> p_k/q_k.
  The k = 0 term {oo -> b_0} has bottom row (1:0) whether b_0 = 0 (a < m/2) or 1 (a > m/2); later symbols depend only on
  the q's. Code yn(): oo -> b, 0 -> oo, else b + eps * IV[y]; ix() applies det. Rounding (2num + den)/(2 den) and the
  exact stop at rem = 0 are fine (|rem| <= den/2, so b_k >= 2 and q_k increase).
- Lemma 5 (H prefix tree): correct, with one wording fix (fix 3). Partition: at a node (all q < Q) children b in
  [bmin, b*) are nodes, t_(k+1) >= b* is the leaf; a/m is never a node endpoint because q_k < Q < m. Leaf parametrisation
  m = q_k U + q_(k-1) V, a = p_k U + p_(k-1) V is unimodular, so gcd(U, V) = gcd(a, m) and the a0 == 0 skip removes
  exactly the non-units; V == m q_(k-1)^(-1) with q_(k-1)^(-1) == (-1)^(k-1) p_k (mod q_k) (code: k odd -> p_k, even -> -p_k);
  a(V + q_k) - a(V) = -det_k = (-1)^k (code: k even a0++, k odd a0--); V <= floor(m / (b* q_k + q_(k-1))) is U >= b* V.
  r = U/V = 1 is impossible since q_k + q_(k-1) < 2Q <= m. Concatenating the prefix with Euclid of (U, V) is the regular
  CF that A's Euclid on (m, a) produces (unique CF with last quotient >= 2). The in-program count jobs == p(p-1)/2 guards it.
  Robustness test: H at Q = 2, 3, 7, 50, p/4, p, 4p (and p^2/2 at p = 101) equals the A record at 101, 997, 2957, 14633.
- No optimisation relies on the overflow-prone uint64 r*b % p^2 path: F, G, H do every power mod p^2 in unsigned __int128.

## (2) Independence of G and H (the pair fast_queue uses)
Genuinely different code paths for everything that depends on p: enumeration (powers of a generator vs DFS over CF
prefixes with leaf progressions), continued fraction (nearest-integer vs regular), P^1 update (yn/ix vs nx/PH),
s(a) (e * s(g) from ONE Fermat quotient vs per-residue Fermat-quotient table + Lemma 2), accumulation (bucket by e mod p
vs bucket by s). This is the same diversity as A (regular) vs B (nearest-integer): H is A's family, G is B's family.
Shared: A's Manin table, D, the factor 2 and iD, the binomial-mod-p formulas. The table is not a loss against A/B:
I checked B's table is exactly -A's table entrywise (392 numbers), and G run on B's table gives exactly -T at
101, 997, 2957, 14633. The shared normalisation is p-independent and pinned by the 175-prime match. So G = H is an
acceptable two-program check for new primes; no third program is needed. (F is H's sibling, not an independent second.)

## (3) Overflow audit (p up to 10^6; the programs accept p <= 3e6)
- F: m <= 9e12; Euclid in uint64; S3 += (i128)jj * j * v (cast first, i128 ~1e26 |v| max); all mod-p products < p^2.
- G: cur * g in uint64 only when g m < 2^63, else u128 (flag `wide`); 2 num + den <= 3m; int64 rem; buckets int64.
- H: p_k U <= a < m (no overflow); q_(k-1) V0 < Q^2; (m % q_k) * iq in u128; s = S0t + j I0t < p^2 < 2^53 reduced by a
  double estimate with exact +-p correction loops; leaf and job fields 32/64-bit sufficient for p <= 3e6.
- UBSan builds (-fsanitize=undefined, signed-integer-overflow, bounds) of F, G, H: exact A records at 101, 997, 2957, no trap.
- A/B BUG CONFIRMED with my own demo (ovf.c, A-style uint64 r*b%m vs u128): wrong a^(p-1) mod p^2 for 0/2000 bases at
  65,521, 5/2000 at 65,537, 6/2000 at 65,539, 2000/2000 at 99,991 and 999,983.
- A/B SAFE below 65,536: largest prime 65,521 has m < 2^32, so r*b < 2^64 in pw/mp; A's per-row Q sums < p^2; B reduces
  T every 2^20 terms (< 2^37); symbol code uses residues mod 389 only. All certified primes (<= 48,859) are unaffected.
- Caution on the claim's wording: A's pw and B's mp are the SAME square-and-multiply, so at j = 0 they overflow
  identically; "A = B prevents false certificates" is very likely but NOT proved. Fix 1 makes it moot.
- Symbol level: 3000 random (a, m), 60% with m = p^2 for p in {65537, 99991, 524287, 999983, 1000003, 2015239}, rest
  m < 10^12: F == A, G == A on 3000/3000; G with B's table == -A 3000/3000; B binary with B table == A (2000/2000; B's
  own sign convention, consistent with "raw B prints -T").

## (4) Re-runs (own driver; records read directly from the jsonl files)
- F, G, H at 5, 7, 11, 13, 101, 503, 997, 1213, 1493, 1951, 2521, 2957, 6661, 14633, 15101, 16231: all four T_j equal to
  BOTH the A and the B record, exactsum 0 (16 primes; 16231 gives T = 0, the known exception).
- G and H at 48,859: [0, 0, 8371, 23788] = A = B records; CPU G 49.3 s, H 25.8 s (load 85-95), exactsum 0.
- Reds (mine, not the author's entry 7): entry 100 -1, entry 389 (oo) +1, entry 388 +2, at 101, 997, 14633: F, G, H
  differ from the record in 27/27 runs.
- New prime 65,537 (above the A/B limit; no A/B reference possible): H = [0, 0, 30167, 60855], exactsum 0 (48.1 s CPU);
  G = [0, 0, 30167, 60855], exactsum 0 (91.1 s CPU): G == H. T_2 != 0. This is a referee test, not a certificate (fixes first). a_p(65537) = 58 by my own Legendre count (ordinary).
- Timing claim plausible: H ~22-26 ns/symbol, G ~41-47 ns/symbol here, consistent with the claim (not re-profiled vs A/B).

## Fixes (required before fast_queue certifies)
1. run_queue.zsh (and/or sha389_A.c, sha389_B.c) must REFUSE p > 65,521 explicitly (print ERROR, no record), instead of
   relying on A != B; the overflows of A and B are correlated (same pw algorithm).
2. b210_fastq_check.py: also require exactsum == 0 for both H and G (free internal check, both print it; true for all
   p since L(E,1) = 0) and that H's output has no ERROR line (already NO-OUTPUT via field count: fine).
3. Claim text Lemma 5: "m = p^2 >= Q^2 > every node denominator" should read "m = p^2 > Q > every node denominator"
   (the proof needs only Q < m and 2Q <= m). Section 4: replace "they would most likely disagree" by fix 1.
Optional: TMO = 3600 s caps fast_queue near p ~ 2.5e5 at today's load; raise it before going past the frontier.

## What this does not claim
Nothing about Sha beyond Theorem 1 (refereed 25 Nov) with a valid program pair. Program speed-up is engineering (Tier 5).
The >= 10x target is not met (author's own dated negative; I did not re-profile A/B).

Process note: two of my bounded runs (perl alarm 280-285 s) were moved to the tool's background by its 120/180 s display
limit; both ended by themselves (one H run at Q = p^2/2, p = 997, was stopped by my own 270 s timeout: that Q has ~4e10 nodes,
a cost, not a correctness, issue). No process of mine is left running.
