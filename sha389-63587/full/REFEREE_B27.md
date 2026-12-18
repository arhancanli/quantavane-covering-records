# Referee report B27 (15 Dec 2026, 23:55 +0400): claims/2026-12-15-b2-7-sha389-ss-34781-36263-45161.md

Fresh, adversarial referee; did not write the claim and did not referee 31,799. No commits, no edits to the claim's files.
Own files: this report + research/millennium/bsd/referee/b27_20261215/ (chk_b27_indep.py, indep.log, checkers.log).

**VERDICT: ACCEPT WITH FIXES (wording only; no fix changes a number or the conclusion).**
I sign: Sha(389a1/Q)[p^oo] = 0 for p = 34,781, 36,263, 45,161 (Theorem 2, S = 2) and p = 48,859 (Theorem 1, T_2 = 8371).
With Stein-Wuthrich Thm 12.3 and the earlier refereed list: **Sha(389a1)[p^oo] = 0 for every prime p <= 48,859 except
p = 16,231.** Tier 5. This does not prove Sha(389a1) finite.

## (1) Per prime (re-run: referee/b27_20261215/chk_b27_indep.py, 34 s, ~300 MB, 1 core; cypari2 venv on the SSD, read-only)
- a_p by my own numpy point count (no PARI; (2y+1)^2 = 4f(x)+1, square-count table) and by PARI ellap, agreeing:
  a_34781 = a_36263 = a_45161 = 0 (supersingular), a_48859 = 96 (ordinary, 96 != 1 mod p: not anomalous); all four prime.
- Records (one line each, A and B): T and r0 identical in A and B; v_Reg_gamma = [0,0] in both.
  34,781: T = [0,0,7841,16684], r0 = 21311; 36,263: [0,0,20930,3445], 10465; 45,161: [0,0,42247,27406], 43704.
  S = T_2 * r0^-1 mod p recomputed by me = 2 at all three (unit). 48,859: T = [0,0,8371,23788] in A and B, T_2 != 0 mod p.
- Self-test lines present in all 8 logs (cf/nicf_vs_mseval mismatches=0 of 3000).
- Checkers re-run on the live files (checkers.log): b26_ss_check.py "RESULT THM2-SS ... VERDICT PASS certified=[34781,
  36263, 45161] red_controls=OK" (5/5 reds); b27_queue_check.py "RESULT THM1-ORD ... VERDICT PASS certified=1
  range=[48859,48859]" (7/7 reds accepted).
- Sources: sha256 prefixes match the claim (3938ce36e83aa908, 580d7204b3bc38cf, 7147a10cf96f0c88, 3f0945cf7b8fa04b;
  checkers 0a2a5fda4a6a0bc2, 4a91bde37eb365b1); git: the four program files last changed in 4a5b7da56c (25 Nov), working
  tree clean -> programs are those of the refereed 25 Nov certificate.
- Hypotheses. H1/H2 above. H3: Delta = 389 (PARI), ord_389(Delta) = 1 -> transvection in inertia at 389; supersingular
  p > 2 gives irreducible rhobar (level-2 fundamental character); with det = cyclotomic, image = GL_2(F_p) for p >= 5,
  hence contains SL_2(Z_p). H4: j = 2 <= p - 2. H5: PARI ellsaturation(E, [(-1,1),(0,0)], 50000) = [(0,0),(1,-1)]
  reproduced; height-matrix determinant ratio 1.00000000000000 (so the basis is saturated at every p <= 50,000; also
  (-1,1)+(0,0) = (1,0)). H6: prod c_v = 1, torsion trivial (PARI), N = 389 squarefree. H7: v(r0) = 0 in A and B.
  Theorem 1 at 48,859: good ordinary, p >= 5, j = 2, T_0 = T_1 = 0, T_2 unit; no regulator needed.

## (2) "All 17 supersingular p < 48,859"
Own count + PARI: supersingular p <= 48,859 are exactly 2, 107, 599, 1049, 2957, 6661, 8263, 9397, 9551, 14633, 15101,
28591, 30671, 30869, 31799, 34781, 36263, 45161 (18 primes; p = 2 has a_2 = -2, so 2 | a_2). The 17 ODD ones: <= 15,101
inside the refereed "every p < 16,231"; 28,591, 30,671, 30,869 (25 Nov certificate), 31,799 (REFEREE_SS31799), 34,781,
36,263, 45,161 (this report). p = 2 is covered by SW Thm 12.3 ("for 2 and ..."). Correct after FIX 1.

## (3) Stein-Wuthrich Thm 12.3, read first-hand
Source: the AUTHORS' PDF wstein.org/papers/shark/shark.pdf (journal-style preprint "Volume 00"; fetched 15 Dec, text
extracted with pypdf). The AMS published PDF returned HTTP 403; I did not see the journal version. Verbatim (p. 32):
"Theorem 12.3. Let E be the rank 2 elliptic curve of conductor 389. Then for 2 and all 5,005 good ordinary primes
p < 48,859 except p = 16,231 we have Sha(E/Q)[p] = 0. ... This only excludes the following bad or supersingular primes and
the good ordinary prime 16,231: p = 107, 389, 599, 1049, 2957, 6661, 8263, 9397, 9551, 14633, 15101, 28591, 30671, 30869,
31799, 34781, 36263, 45161." Proof: "a computation ... several weeks CPU time". No extra hypotheses in the statement.
Cross-checks: my count of good ordinary odd p < 48,859 is 5,005 (incl. 16,231), matching; their excluded list = the 17
odd supersingular + 389, matching my list. Sha[p] = 0 implies Sha[p^oo] = 0 (a nonzero p-primary element has a multiple
of order p). Strict bound "< 48,859": 48,859 itself is NOT covered by SW; it is covered by Theorem B here.
Union for p <= 48,859: p = 2 (SW); every good ordinary p != 16,231 below 48,859 (SW; includes 3); p = 389 (the lab's
earlier published repo result, inherited in the 25 Nov referee report as part of "every p < 16,231", not re-refereed
there or here); the 17 odd supersingular (section 2); 48,859 (Theorem B). Nothing is left out except 16,231. The
conclusion follows rigorously, with the ordinary range (16,231, 48,859) resting on literature, not lane computation.

## Fixes (wording)
FIX 1: "all seventeen supersingular p < 48,859" -> "all seventeen ODD supersingular p < 48,859 (p = 2, also
supersingular, a_2 = -2, is in SW Thm 12.3)".
FIX 2: Corollary in sec. 1 says "every prime p < 48,859 ... EXCEPT 16,231"; with Theorem B state "every p <= 48,859".
FIX 3: sec. 4b red list says "jsonl edited but log not -> FAIL"; the live checker returns INCOMPLETE (accepted as a
catch). Say "-> not PASS (INCOMPLETE)".
FIX 4: cite SW Thm 12.3 as read from the authors' PDF (wstein.org/papers/shark/shark.pdf), journal version not seen.
FIX 5: name the source for p = 389 (lab's earlier repo quantavane-sha389, inherited) when listing "every p < 16,231".

## Refereed list after this verdict
Sha(389a1)[p^oo] = 0 for every prime p <= 48,859 except 16,231. Lane certificates (not literature): every p < 16,231 as
previously refereed (whose ordinary part itself uses SW), supersingular 28,591, 30,671, 30,869, 31,799, 34,781, 36,263,
45,161, ordinary 48,859. Literature: good ordinary p in (16,231, 48,859) by SW Thm 12.3. Open below 48,859: 16,231 only.
