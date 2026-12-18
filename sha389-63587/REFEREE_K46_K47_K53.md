# REFEREE K-46 / K-47 / K-53 (fresh adversarial referee, 18 Dec 2026, 21:51-22:3x +04)
The referee wrote none of the three claims. Read: goal/FOCUS_20261213.md (referee rule), twobook/LANE_NOWAIT.md, the three
claims, the 25 Nov certificate (Theorem 1), the K-35 claim head, REFEREE_B210/B214/B215 (checker chain), b210_fastq_check.py,
b214_tally.py header, Zhang CJM 2014 Thm 1.4 first-hand (lit/r18/zhang14_Kconj.txt l. 222-236). Own code: research/millennium/bsd/ref_k53/
(refT.c, ref_table.py, refD.py, gap.py, cmp.py, ref_barrier.py, run_*.zsh; outputs *.out / *.log there). Nothing in a live
directory was written; pids 35501 and 3633 untouched.

## VERDICTS
- A (K-53): ACCEPT WITH FIXES. Proposition K53-R holds at the stated tier: Sha(389a1/Q)[p^oo] = 0 for EVERY prime p <= 63,587
  (computer-assisted, internal referee, same tier and same Theorem 1 as the published 54,581; not peer reviewed). The regulator-
  Wieferich prime 32,667,367 (D(p) == 0 mod p) is CONFIRMED by an own program. Fixes are wording/provenance; none touches soundness.
- B (K-46): ACCEPT WITH FIXES. Theorem K46-M, its moment form, Lemma K46-B (numbers) and Lemma K46-S3 are correct.
  Novelty LOW: the rank part is the Poonen-Rains remark (JAMS 2012, Sec. 1); see B-F1.
- C (K-47): ACCEPT WITH FIXES. T1 correct; T0 correct after C-F1; W(i) correct; W(ii) correct for r_an = 0 given inputs a-d
  (a and d re-pinned in C-F2); the Corollary "(W) EQUIVALENT to ud{r_an >= 2} = 0" is only CONDITIONAL (C-F3). Novelty LOW.
- Publishable today: the record "every prime p <= 63,587" (wording fixes A-F1, A-F2 applied in the public text). Not publishable
  as theorems of ours: K46-M (folklore-level), K47-T0/T1 (elementary/folklore). K46-B table and K47-W may go out as small notes.

## A. K-53
A1 Checker re-run (accepted checker b210_fastq_check.py, pins checked by the checker itself) on fastq_main + k53/fq54583 + k53/fq_after:
  `RESULT B210-FASTQ records=1347 primes=1346 certified=1346 range=[48869, 63599] not_certified=[] unpinned=[] reds=['T2=0(exception)',
  'H!=G', 'BAD-P', 'NO-OUTPUT', 'EXACTSUM!=0', 'EXACTSUM!=0']` (ref_k53/ref_cert_new.txt). The lane's list (1,342 primes) is a subset;
  the 4 extra are 63,577 / 63,587 / 63,589 / 63,599 (queue pid 35501 kept running). fq_k53.zsh differs from fast_queue.zsh ONLY in
  the disk gate (diff read); sha256 prefixes of H.c, G.c and table A equal the pins (a2475bce.., 13862a42.., 24456581..).
  Own record re-check (gap.py, PARI ellap, independent of the checker's numpy a_p): every complete record of every new prime has
  H = G, exactsum 0, one T, a_p != 0 mod p, T_2 != 0 mod p: 0 exceptions.
A2 Independent recomputation of T_0..T_3 (ref_k53/refT.c, written by the referee): plain regular continued fraction of a/p^2
  (Manin's trick, one Manin symbol per partial quotient), own 390-entry table built from PARI msfromell(E,1) (NOT the pinned
  table A), s(a) == -q_p(a) from own Fermat-quotient tables. Validation: CF sum = PARI mseval([oo, a/m]) on 400 random paths
  (bad = 0); refT = pure-PARI T_j (mseval per a, direct Fermat quotients) at p = 5, 7, 11, 13, 37, 101 (all equal, both the
  half-range and the full-range modes). Sample (seed 20261218, 9 random primes of (54,581, 63,559] + 54,583, 63,577, 63,587):
  `RESULT REF-CMP lines=12 match=12 mismatch=0 K53C_congruence=12/12`
  | p | T (referee) = H = G | a_p | D(p) |   | p | T (referee) = H = G | a_p | D(p) |
  |---|---|---|---|---|---|---|---|---|
  | 54583 | 0 0 45859 42104 | 228 | 22922 | | 58897 | 0 0 27085 51301 | -88 | 26102 |
  | 54767 | 0 0 1332 20184 | -130 | 6212 | | 59471 | 0 0 21619 23810 | -205 | 31415 |
  | 55001 | 0 0 50298 53743 | 148 | 29782 | | 61007 | 0 0 21514 39077 | 23 | 26381 |
  | 57557 | 0 0 37788 22945 | 262 | 8470 | | 63473 | 0 0 6999 24985 | -210 | 21491 |
  | 57679 | 0 0 17940 38004 | 386 | 22664 | | 63577 | 0 0 12582 22637 | -170 | 39200 |
  | 57751 | 0 0 17493 4481 | 83 | 47871 | | 63587 | 0 0 4016 57010 | -28 | 8620 |
  All four numbers equal the queue's at all 12 primes (same normalisation: refT gives T(101) = 0 0 12 92, the checker's own control).
  Full-range run (no a -> -a symmetry) at 54,583: `REFT p=54583 T=0 0 45859 42104 exactsum=0 full=1` (equal).
A3 No gap (ref_k53/gap.py): union of the published list full/runs/b214_20261218/certified_primes.txt (6,305 primes, incl. 2, 3, 389
  and all 28 supersingular p < 100,000), {16,231} (CERT-R, REFEREE_B215; also K-35/K-36) and A1's list:
  `RESULT REF-GAP X=63587 primes=6372 missing=[] count_missing=0` (also X = 63,589 and 63,599: missing=[]). The three supersingular
  primes in (48,859, 63,587] (58,631, 61,751, 62,801) are C3 (Theorem 2) in the published list; there is NO anomalous prime
  (a_p = 1) in (54,581, 63,587] (PARI), so the a_p != 1 clause of K35-A plays no role here.
  Re-run today of b214_tally.py --red (read-only): `certified=6376 (C1=5024 C2=1341 C3=11) smallest_uncertified_other_than_16231=54583
  STATEMENT='every prime p <= 54581 except 16231' red=OK VERDICT PASS`: the tally does not read k53/fq54583 or k53/fq_after, so on
  its own it still says 54,581. The record above 54,581 rests on A1 + A3 (see A-F2).
A4 D(32,667,367): own program ref_k53/refD.py (8-term division-sequence ladder, Shipsey/Stange doubling, mod p^2; formula
  h(P) = q_p(-psi_{m-1} psi_{m+1})/(2m^2), m = #E(F_p), D = h1 h2 - <P1,P2>^2 by polarisation via P1+P2 = (1,0)). Checks: exact
  ladder = PARI ellmul (x(nP) and denominator psi_n^2) for n <= 40 at P1, P2, P1+P2; Reg_p/p^2 == 4 D (mod p) against PARI
  ellpadicregulator at all 120 ordinary non-anomalous p < 700 with D != 0 (`outcomes={1}`). The formula also follows by hand: for
  mP in E_1, sigma(t)/t = 1 + O(t^2) (a1 = 0), t/psi_m = -phi_m/omega_m, omega_m^2 == phi_m^3 (mod psi_m^2), phi_m == -psi_{m-1}psi_{m+1}
  (mod psi_m^2), and (1/p) log_p(u) == -q_p(u). Results: `REFD p=32667367 a_p=6260 D=0`, `REFD p=16231 a_p=128 D=0`;
  scans `[32666000, 32669000] ... D_zeros=[32667367]`, `[7, 1500000] ordinary_nonanomalous=114023 D_zeros=[16231]`.
  Own census on [1.5e6, 1.0262e8] (6 shards, done 22:23): D_zeros = [32667367] only; ordinary non-anomalous primes 7 <= p <= 1.0262e8 tested: 5,902,825 (lane: 5,902,826 ordinary incl. p = 5). So the D-zeros up to 1.0262e8 are exactly {16,231, 32,667,367}, by two programs.
A5 Sec. 3 (K53-C, T_2 == 8 (a_p - 1)^2 D(p)): reproduced at 12/12 primes with the referee's own T and own D (two programs the lane
  did not write). Still evidence, correctly labelled; the claim's own circularity remark is right.
A6 Sec. 4 (uniformity): nothing claimed as proved; the heuristic counts are labelled. Agree that no explicit B follows from A1-A6.
Fixes A:
  A-F1 Make the numbers consistent: title "63559", Sec. 2 heading, Sec. 4 last paragraph ("smallest p not proved: 63,577") and
       Sec. 2(e) must all say: every prime p <= 63,587; smallest p not covered by THIS claim 63,589 (the queue has since certified
       63,589 and 63,599 by the same checker; the coordinator may restate at publication after re-running A1 + A3).
  A-F2 Provenance: the refereed tally (B214) cannot see the k53 directories. State the record as "published list (B214 tally)
       + {16,231} + b210_fastq_check over fastq_main, k53/fq54583, k53/fq_after + gap script", paste the RESULT lines of A1 and A3,
       or add the k53 directories to the tally's input and re-run it so ONE refereed program prints the statement.
  A-F3 Sec. 2(c) relies on "queue = all primes"; the b210 checker reports a range, not gaps (REFEREE_B215). Cite a gap check
       (A3's line) explicitly.
  A-F4 No referee file contains the 54,581 statement itself; say "the B214 tally over the checkers accepted in REFEREE_B210,
       B212-B215, B28" instead of "accepted by earlier referees".
  A-F5 Sec. 4 A3 paraphrases Kolyvagin's structure theorem loosely ("corank 2 iff some kappa_l != 0 with ONE l"); cite the exact
       statement or label it as a paraphrase (it is not used in any proof).
  A-F6 Sec. 5 census and elliptic-Wieferich lists stay Tier 5; the "only D-zeros <= 1.026e8" sentence may cite A4's independent census.

## B. K-46
Line-by-line:
- Inclusion NC subset Ex0 u B_p u Z_p u {s_p >= 2} (p >= 11): checked. Outside Ex0 u B_p: good ordinary, rho_{E,p} surjective,
  E(Q)[p] = 0, two primes with ord_q Delta = 1 (minimal at q >= 5; q = 2 impossible as 16 | Delta) give Tate-curve ramification
  of E[p] at both, so SU 2014 Thm 2's ramified prime q || N, q != p exists, and Zhang Thm 1.4's (3) holds (#Ram >= 2; first-hand
  l. 226-229). Outside Z_p, Zhang's (2) holds (p | ord_q Delta iff E[p] unramified at multiplicative q). s_p = 0: Sel_{p^oo} finite,
  SU Thm 2 => L(E,1) != 0 (no anomalous restriction: the factor (1 - 1/alpha)^2 is nonzero), Kolyvagin => rank 0, Sha finite.
  s_p = 1: E(Q)[p] = 0 gives Sel_p = Sel_{p^oo}[p]; Cassels-Tate makes the finite part a square, so corank = 1; Zhang 1.4(i)
  gives r = r_an = 1 and Sha finite. Correct.
- Densities: Duke 1997 (no exceptional primes, box ordering) transfers to minimal pairs (positive share 1/zeta(10)); CM curves
  lie in Ex0. "Fewer than two q with q || Delta" has density 0 (finitely many local conditions at a time, sum 1/q diverges).
  B_p: correct orders (2/p and << log p/sqrt p). Subadditivity of upper density is all that is used. Correct.
- Moment form: avg #Sel_p >= 1 + (p^2 - 1) P(s_p >= 2). Correct; M_p = o(p^2) along an infinite set of primes suffices.
- K46-B: the five constraints hold on each event (checked by hand); it is a model-existence statement. Own recomputation
  (ref_k53/ref_barrier.py, Poonen-Rains law summed directly, mpmath 30 digits): m{5} = .1074975962, m{3} = .2012442792,
  m{3,5} = .03747530739, m{2,3,5} = .02168483257 (cap .9783151674), m{2,3,5,7} = .003149181242, m{7} = .07419201237,
  m{97} = .005155729326: all equal the claim's values to 10 digits.
- K46-S3: correct (Zhang 1.4(ii) contains the parity step; r_an = 2 forces w = +1, r_an = 3 forces w = -1).
Fixes B:
  B-F1 Novelty: Poonen-Rains (JAMS 25 (2012), Sec. 1) state that their Conjecture 1.1(b) (avg #Sel_p = p + 1) for an infinite
       sequence of primes implies that curves of rank >= 2 contribute nothing and 100% have rank <= 1. K46-M = that remark with
       o(p^2) (same proof) + the Bhargava-Skinner-Zhang step (SU + Zhang one prime at a time) for "rank = r_an, Sha finite". Cite
       both; present as a recorded reduction, not a new theorem.
  B-F2 Z_p without Bhargava-Shankar: multiplicative q with p | ord_q Delta has q^p | Delta, p >= 11, q !| A; for each A at most 2
       classes of B mod q^11; so #(Z_p, H <= X) << X^(5/6) sum_{q >= p-1} q^-11 + X^(1/3 + 1/11). Elementary, uniform in p; replaces
       the unpinned citation (claim's F4).
  B-F3 State K46-B as "there exists a law meeting the listed constraints with P(r >= 2) = m(P)", and say which true constraints
       it ignores (r <= s_q and the SU/Zhang converse for q outside P); the "at most 1 - m(P)" sentence is informal.

## C. K-47
- T1: checked (local factors (p^-5 - p^-10)/(1 - p^-10) and (1 - p^-5)/(1 - p^-10); product zeta(10)/zeta(5) d^-5; tail
  << X^(5/6) M^-4 + O(X^(1/2)); total mass 1). zeta(10)/zeta(5) = .965346496091636 (own mpmath). Correct.
- T0: true and elementary (natural density in d ignores finitely many d per family). As written it gives, for each D0, a world
  with ud(not Q') >= .96535...(D0); see C-F1 for the single-world form.
- W(i): checked; it is K46's curve-by-curve inclusion averaged over the window; B_p bounds are uniform for p <= (log X)^A. Correct.
- W(ii) (r_an = 0): the chain sum_{p | #Sha, p in W} log p <= log num(L/Omega) <= C log X and share <= 2C/log X is right given
  a-d. (b) convexity |L(E,1)| << N^(1/4) log N: fine. (c) Omega H^(1/12) bounded below: the scaling and compactness argument is
  right (at nodal degenerations the real period has a finite positive limit or tends to +oo, depending on where the node
  sits relative to the real component; the claim's "tends to +oo" is not always so, but only the lower bound is used; the cusp
  A = B = 0 is not on H = 1).
Fixes C:
  C-F1 T0 single world: remove {E0^d : |d| <= f(H(E0))} with f -> oo slowly: finitely many d per family (S unchanged) and box
       mass -> 1. Or state "cannot prove ud(not Q) <= c for any fixed c < 1".
  C-F2 Input a: Kato's divisibility alone gives ord_p #Sha <= ord_p(L(E,1)/Omega) under (G_p) (the #E~(F_p)_p^2 factors cancel
       at anomalous p); SU is not needed. Input d: L(E,1)/Omega_E has bounded-height denominator (Manin-Drinfeld: order of the
       image of (0) - (oo), a rational torsion point, times the Manin constant and isogeny factors); any N^C suffices; pin a source.
  C-F3 The Corollary is CONDITIONAL on the r_an = 1 window statement. Unconditionally: (W) => ud{r_an >= 2} = 0 (W(i)), and
       ud{r_an >= 2} = 0 + [r_an = 1 window] => (W). Fix Sec. 0, Sec. 3 Corollary and "Fate" accordingly.
  C-F4 Use B-F2's elementary Z_p bound in W(i) (no fixed-M uniformity citation needed).
  C-F5 Sec. 1 map: only the Smith abstract is first-hand; keep the "as known to the lane" label. The sentence "for p >= 7 not even
       limsup avg #Sel_p < oo is known" is believed correct but was not checked here.
Novelty C: T1 is an elementary local-density computation (density computations of this kind are in the Weierstrass-model density
literature, e.g. Cremona-Sadek; not checked first-hand here); T0 is folklore (each twist family has density 0 in the height box);
W is a small reformulation, plausibly unprinted. LOW overall.

## Re-run (from research/millennium/bsd/ref_k53)
  cc -O3 -o refT refT.c; python -I ref_table.py   (table + validation + small-p PARI T)
  nohup zsh run_sample.zsh &!   (12 primes + full-range 54,583; ~15 min at load 50); python -I cmp.py
  python -I ../full/code/b210_fastq_check.py ../full/runs/b210_20261216/fastq_main ../k53/fq54583 ../k53/fq_after --write ref_cert_new.txt
  python -I gap.py 63587;  python -I refD.py 16231 32667367;  python -I refD.py pari;  nohup zsh run_census.zsh &!;  python -I ref_barrier.py
  (python = ~/quantavane-engine/.venv/bin/python)
