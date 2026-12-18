# K-53 (D1 BSD, S4 for 389a1): the non-uniform input of K35-A, five uniformity attempts, the record to p <= 63,587, a regulator-Wieferich census to 10^8+ (18 Dec 2026)

Status: REFEREED, ACCEPT WITH FIXES (REFEREE_K46_K47_K53.md, claim A, 18 Dec 2026); fixes A-F1..A-F6 applied 18 Dec 22:3x +04. Tiers:
- Sec. 2 (Proposition K53-R, the record): computer-assisted, the SAME pipeline and checker as the published record
  (Theorem 1 of claims/2026-11-25-sha389-certificate.md; fast programs H and G; checker b210_fastq_check.py with reds).
  New computation here: ONE prime (54,583). The other 1,341 primes were computed by the coordinator's fast queue; this step
  re-ran the checker on its records; 63,577 and 63,587 by K-53's queue (pid 35501, same pinned sources). Internal referee
  (REFEREE_K46_K47_K53.md A1-A4); not peer reviewed.
- Sec. 3 (Observation K53-C): numerical evidence (two independent sides at 1,342 primes), NOT a theorem.
- Sec. 4 (uniformity): no explicit B results. The failing step is named; the heuristic count is labelled HEURISTIC.
- Sec. 5 (census + factory): Tier-5 data, two programs (A in C, B' in Python, plus PARI for p < 3000), reds. Survivors are candidates.
Nothing here proves finiteness of Sha(389a1). No odds are given.

E = 389a1: y^2 + y = x^3 + x^2 - 2x, N = 389 prime, Delta = 389, E(Q) = Z P1 + Z P2, P1 = (-1,1), P2 = (0,0), P1 + P2 = (1,0),
no torsion, c_389 = 1, r = r_an = 2.

## 0. Intuition (written first)
Why the per-prime criterion works: Kato puts f_E (char. series of the Iwasawa Selmer dual) inside L_p, Schneider/Perrin-Riou say
ord_T f_E >= 2 with leading term eps_p * Reg_gamma * #Sha(p). So the T^2-coefficient c_2 of L_p sees #Sha(p) TIMES Reg_gamma.
Why it cannot be uniform in this form: mod p, Reg_gamma is (Lemma FQ, refereed 26 Nov) a 2x2 determinant D(p) of Fermat quotients
q_p(phi_m(P)) of division-polynomial values with m = #E(F_p) ~ p, i.e. Fermat quotients of integers with about p^2 digits that
change with p. Nothing makes such a quantity nonzero for all large p (Wieferich finiteness is open even for base 2), and in the
random model it vanishes with probability 1/p, so sum 1/p = infinity predicts infinitely many "regulator-Wieferich" primes.
Extremal examples: p = 16,231 (known) and, new today, p = 32,667,367: D(p) = 0, so c_2 == 0 mod p is FORCED (K35-A(v)) and the
level-p^2 certificate is blind there by necessity. What does the work in every route tried: an object attached to ONE prime p
(L_p, Kolyvagin primes l = -1 mod p, Kurihara primes l = 1 mod p, Hida/anticyclotomic towers at p). The missing idea is a
p-independent object whose reduction mod p controls Sel_p for all p at once; in rank 1 the Heegner point is that object
(one global point, its index); in rank 2 no such object is known.
Units: c_j in Z_p (Neron period, Manin constant 1); D(p) in F_p with h = q_p(-psi_{m-1}psi_{m+1})/(2m^2); PARI Reg_p/p^2 = 4D.
Toolbox: Kato, Skinner-Urban, Schneider/Perrin-Riou, Cassels-Tate, Mazur/Serre images, Kolyvagin structure theorem + W. Zhang 2014,
Bertolini-Darmon anticyclotomic, Kurihara numbers (Kim), elliptic divisibility sequences, Fermat quotients, random-model heuristics.

## 1. Theorem K35-A (refereed, REFEREE_K35) and its inputs, with uniformity status
For an odd prime p: (iii) if p is good ordinary, a_p != 1 mod p and c_2(p) != 0 mod p^2, then Sha(E/Q)[p^oo] = 0.
| # | input | per-prime? | status for 389a1 |
|---|---|---|---|
| I1 | p good (p != 389), p >= 5 | uniform | trivial |
| I2 | rho-bar_p surjective | uniform | semistable: Mazur (no p-isogeny, p >= 11) + Serre Prop. 21; p = 5, 7 checked in the 25 Nov certificate |
| I3 | Manin constant prime to p | uniform | c = 1 (inherited from the 25 Nov certificate) |
| I4 | c_v = 1, E(Q)_tors = 0, E(Q) = <P1,P2> | uniform | known |
| I5 | Kato's integral divisibility f_E | L_p | uniform | Kato Thm 12.5 under I2 (semistable: every odd good ordinary p) |
| I6 | Schneider / Perrin-Riou: ord_T f_E >= r, leading term when Reg_p != 0 and Sha(p) finite | uniform | theorem |
| I7 | Cassels-Tate square | uniform | theorem |
| I8 | ordinary: a_p != 0 | case split | p >= 5: a_p == 0 mod p iff a_p = 0 (Hasse). Supersingular p: Theorem 2 (separate per-prime S-criterion) |
| I9 | non-anomalous: a_p != 1 | case split | p >= 7: a_p == 1 mod p iff a_p = 1. Anomalous p: Theorem 1 on T_2 in the fast queue (per prime) |
| I10 | c_2(p) != 0 mod p^2 (level p^2 data; Theorem 1 tests T_2 != 0 mod p) | PER PRIME, NOT UNIFORM | cost ~2.9e-8 p^2 CPU-s (H+G); mod-p shadow 8(a_p-1)^2 D(p) (Sec. 3) |
So the non-uniform input is I10 (and the case splits I8, I9, which route a prime to another per-prime test). Its height shadow is
D(p) != 0 mod p, a Schneider-type statement (Reg_gamma a p-unit) of Wieferich type. Expected by the brief; confirmed.

## 2. Proposition K53-R (record): Sha(389a1/Q)[p^oo] = 0 for every prime p <= 63,587 (and every supersingular p < 100,000)
Provenance (A-F2, A-F4): the record = published list (B214 tally over the checkers accepted in REFEREE_B210, B212-B215, B28)
+ {16,231} (CERT-R, REFEREE_B215; K-35/K-36) + b210_fastq_check.py over fastq_main, k53/fq54583, k53/fq_after + the gap script
ref_k53/gap.py. The B214 tally does not read the k53 directories, so on its own it still prints 54,581; the step above 54,581
rests on the two referee RESULT lines below.
- Checker union (REFEREE A1, ref_k53/ref_cert_new.txt): `RESULT B210-FASTQ records=1347 primes=1346 certified=1346
  range=[48869, 63599] not_certified=[] unpinned=[] reds=['T2=0(exception)', 'H!=G', 'BAD-P', 'NO-OUTPUT', 'EXACTSUM!=0', 'EXACTSUM!=0']`
- Gap check (REFEREE A3, ref_k53/gap.py): `RESULT REF-GAP X=63587 primes=6372 missing=[] count_missing=0`
- Tally re-run (read-only): `certified=6376 (C1=5024 C2=1341 C3=11) smallest_uncertified_other_than_16231=54583
  STATEMENT='every prime p <= 54581 except 16231' red=OK VERDICT PASS` (blind to k53/, see above).
- Referee's independent T_0..T_3 (refT.c, own Manin-symbol table) at 12 sample primes: `RESULT REF-CMP lines=12 match=12 mismatch=0`.
Proof. (a) Published list (full/runs/b214_20261218/certified_primes.txt, RESULT B214-TALLY certified=6305, STATEMENT 'every prime
p <= 54581 except 16231': the B214 tally over the checkers accepted in REFEREE_B210, B212-B215, B28) plus 16,231 (K-35/K-36, CERT-R in REFEREE_B215). The tally's smallest uncertified prime other than 16,231 was 54,583
(main queue attempt 1: H finished, G missing: 'NO-OUTPUT').
(b) 54,583 by this step: k53/fq_k53.zsh (a copy of full/runs/b210_20261216/fast_queue.zsh, ONLY change: disk gate 1.5 GB instead
of 3 GB; same pinned sources, START line sha256 a2475bceaeedb0c5 13862a420a15bf15 24456581e1b48b3c = the main queue's):
`RESULT p=54583 H=[0 0 45859 42104] G=[0 0 45859 42104] exactsum=0/0 PRE-PASS`, checker `certified=1 ... reds=[...6 reds fired]`.
a_54583 is checked by the checker's own a_p code; T_2 = 45,859 != 0 mod p, so Theorem 1 gives Sha[54,583^oo] = 0.
(c) Checker re-run on the main queue's records plus (b): `RESULT B210-FASTQ records=1343 primes=1342 certified=1342
range=[48869, 63559] not_certified=[]` (k53/out/certified_fastq_k53.txt). The queue is ascending over every ordinary/anomalous
prime in (48,859, 100,000), supersingular primes by Theorem 2 (C3, 11 primes). The checker reports a range, not gaps
(REFEREE_B215); absence of gaps is the separate gap check `RESULT REF-GAP X=63587 primes=6372 missing=[] count_missing=0` (A-F3).
(d) Union: `RESULT K53-CONTIG2 certified_total=6378 smallest_uncertified=63577 largest_below=63559` (intermediate step at 63,559; superseded by (e) and the provenance lines above).
(e) Addendum 21:50 +04 (the record statement, QED computer-assisted): K-53's queue (pid 35501, same pinned sources) ran 63,577 (T_2 = 12,582) and 63,587 (T_2 = 4,016), H = G,
exactsum 0; checker `RESULT B210-FASTQ records=2 primes=2 certified=2 range=[63577, 63587] not_certified=[]` (reds fired);
`RESULT K53-CONTIG3 certified_total=6380 smallest_uncertified=63589 largest_below=63587`. So, at the same tier: every p <= 63,587.
Smallest prime not covered by THIS claim: p = 63,589 (the queue has since certified 63,589 and 63,599 by the same checker,
REFEREE A1; they are not part of this statement). The main queue (pid 3633) has waited at its
3 GB disk gate since the disk fell to ~2 GB; that, not mathematics, stopped the main queue at 54,581.

## 3. Observation K53-C (evidence, not a theorem): T_2(p) == 8 (a_p - 1)^2 D(p) (mod p) at 1,342/1,342 primes 48,869..63,559
T_2 from modular symbols (H = G), D(p) from Fermat quotients of division-sequence values (program A). Fit over all
K * a_p^j (a_p - 1)^i, |i|,|j| <= 4: only (j, i, K) = (0, 2, 8) fits all 1,342 (next best 1,311 is 'other').
With K-35's c_2 == 8 eps_p D(p), eps_p = (1 - 1/alpha)^2, this says T_2 = alpha^2 c_2 (normalisation INFERRED, not re-derived).
Why this is not a route (checked): given Kato + Skinner-Urban (equality; 389a1: Delta = 389, rho-bar ramified at 389 for all p)
and Sha(p) finite, c_2 = unit * eps_p Reg_gamma #Sha(p); so at a prime with D(p) != 0 the congruence mod p is EQUIVALENT to
Sha(p) = 0. Proving it uniformly is the target itself (circular), which is why it is evidence only.

## 4. Uniformity attempts (brief item 2). Result: NO explicit B. Failing step U(B) named in each.
U(B): "for every good ordinary non-anomalous p > B, c_2(p) != 0 mod p^2; for every supersingular p > B, Theorem 2's S(p) != 0".
A1 Congruence/equidistribution. D(p) = det of q_p(-psi_{m-1}(P_i)psi_{m+1}(P_i))/(2m^2) (Lemma FQ). Every factor depends on p
  through m = #E(F_p); there is no fixed integer whose Fermat quotient is D(p) (factory, Sec. 5: 269,865 controller shapes
  X m^k a_p^j (a_p-1)^i == c q_p(n)^e, X in {D, h1, h2}, n <= 1000, all killed). Proving q_p(N_p) != 0 for all large p for
  p-dependent N_p is beyond any known method (open even for N_p = 2). abc-type arguments (Silverman) would give at most
  infinitely many p with D(p) != 0, not all p, and D(p) != 0 still needs Sec. 3 (circular). Failing step: D(p) != 0 for p > B;
  data: it FAILS at p = 32,667,367 (new), and in the random model fails infinitely often (HEURISTIC: sum 1/p diverges).
  Repair tried: go one digit higher (K35-A(iii), mod p^2): the random model now predicts finitely many failures (sum 1/p^2
  converges) but the L-side c_2 mod p^2 is still a per-prime O(N p^2) computation; no p-independent formula for its second digit.
A2 k28 supersingular handle extended to ordinary p. Every Gal(K/Q)-equivariant anticyclotomic height vanishes on E(Q) x E(Q)
  (K-28 Sec. 0: E(Q) is tau-fixed, tau inverts Gamma_ac), so anticyclotomic (Bertolini-Darmon / Howard) control at ordinary p
  bounds Sel(E/K) only through derived heights at p (b3l1), again per p. Failing step: a NON-degenerate p-independent height on E(Q).
A3 Kolyvagin nu(p) = 1. Zhang 2014 (K-27 coverage) gives Kolyvagin's conjecture (kappa not identically 0) at every good ordinary
  p >= 5; Kolyvagin's structure theorem then gives (PARAPHRASE, not the exact statement, used in no proof; A-F5: see Kolyvagin 1991
  'On the structure of Selmer groups', Thm 1/Cor., and Zhang 2014 Thm 1.4 for the exact form) corank Sel(E/Q) = 2 (so Sha[p^oo] finite) iff some kappa_l != 0 with ONE
  Kolyvagin prime l (l inert in K, p | l + 1, p | a_l), i.e. l > 2p. The Heegner points P_l in E(K[l]) are global, but the
  prime l must move with p; a fixed l serves only p | gcd(l + 1, a_l). Repair tried: replace kappa_l by the chi-components of P_l
  (Gross-Zagier-Zhang, L'(E/K, chi, 1)); the mod-p content is a level-raising congruence (Bertolini-Darmon) for a form of level
  389 l, again p-dependent. Failing step: nu(p) = 1 for all p > B.
A4 Heegner points for a twist + 2-descent/parity. Sha(E/K)[p^oo] = Sha(E/Q)[p^oo] + Sha(E^K/Q)[p^oo] (p odd). GZ-Kolyvagin
  control the E^K summand uniformly in p (one Heegner point's index) when r_an(E^K) <= 1, but give nothing on the E/Q summand;
  parity fixes only corank parity (even). Failing step: no information on the + part.
A5 Mazur-Tate / Kurihara numbers (INVENT MTD of K-52). Kurihara number delta_{l1 l2} != 0 mod p (l_i = 1 mod p, a_{l_i} = 2 mod p)
  gives dim Sel_p = 2 (Kim-Kurihara structure theorem, under Kato/IMC), hence Sha[p] = 0; l1 l2 > p^2, modular symbols at level
  389 l1 l2: per prime, cost > p^2. MTD certifies rank >= 2 (vanishing), never Sha. Failing step: as A3.
A6 The one p-independent invariant at hand: L''(E,1) != 0 (certified). Turning it into Sel_p control for every p at once needs a
  rank-2 Gross-Zagier-Kolyvagin over Q (a Yun-Zhang analogue: a pair of special cycles whose height pairing is L''(1) and whose
  p-adic realisations form a Kolyvagin-type system for every p). That is the S3 missing idea of the K-45 decomposition; S4 for
  389a1 reduces to it. Kato's Beilinson element is p-independent too, but its bottom class over Q is expected to vanish in rank 2
  (Perrin-Riou), and the derived classes that replace it are p-dependent. Failing step: the higher Gross-Zagier formula.
Smallest p not covered by this claim: 63,589 (record: every prime p <= 63,587). B <= 54,581 would have made Sha finite; no B exists from A1-A5.

## 5. Factory D1-K53 (brief item 3) and INVENT (item 4)
Tier 5 throughout (A-F6): the census and the elliptic-Wieferich lists are data, not theorems. The statement "the only D-zeros
<= 1.026e8 are 16,231 and 32,667,367" is confirmed by the referee's independent census (REFEREE A4, ref_k53/refD.py, 6 shards):
D_zeros on [7, 1.0262e8] = {16231, 32667367}, 5,902,825 ordinary non-anomalous primes tested.
One detached process (k53_factory.py, nice 15, < 300 MB, survivors only, disk gate 1.5 GB). Phase A: 269,865 p-independent
controller shapes (Sec. 4 A1) on the 2,243 ordinary primes 5 < p < 20,000: survivors 0. Phase B: census of every prime
5 <= p <= X: a_p (PARI), D(p), local classes (Lemma LOC), INVENT-A value.
Census results at hand-back (out/census.log; final RESULT line pasted in Sec. 5a when the run ends):
- regulator-Wieferich primes (D(p) = 0, ordinary non-anomalous): {16,231, 32,667,367}. Second program B' (Python, memoised
  recursion, multiplier = exact order of each P_i, PARI ellorder) gives D = 0 at both and equals A at 303/303 random primes
  (60,000 < p < 5e7). PARI ellpadicregulator: Reg_p/p^2 = 4D at 418/418 ordinary p < 3,000; v_p(Reg_p) = 3 at 16,231
  (PARI's p-adic regulator overflows a 512 MB stack at p >= 1e5, so it cannot check 32,667,367).
  Random-model expectation of zeros in (16,231, 5e8]: ln ln 5e8 - ln ln 16,231 = 0.73 (HEURISTIC); observed 1.
- elliptic-Wieferich points (p^2 | psi_m(P)): P1 {223, 419, 324,209}, P2 {499, 604,001}, P1+P2 {17, 227, 86,629, 853,429} below
  10^6, EXACTLY the 26 Nov scan (A of G5 = PARI p-adic ellmul, an independent third program); none further so far; double-EW none.
- U_D (no D-zero other than 16,231): KILLED at 32,667,367. U_EW2 (no double elliptic-Wieferich prime): survives (candidate).
INVENT-A (radical, tested today): "the p-adic height vanishes mod p on the local-divisibility line L_p = ker(E(Q)/p -> E(Q_p)/p)"
  (qv = h(v) with v = (T_2, -T_1) built from local classes T_i^2 = (psi_m/p)^2/phi_m). If true it would tie the one-condition
  regulator event to two-condition elliptic-Wieferich events (sum 1/p^2, finite). KILLED: qv == 0 only at p = 41, 167 among
  >3.5 million ordinary primes (random-model count). Data for the next generator: height and local logarithm are independent mod p.
RESULT line format: `RESULT factory D1-K53 generated=G survivors=S largest_p=X`, G = 269,865 + 3, S = survivors (U_EW2 only).

## 5a. Census RESULT (folded 21:42 +04)
`RESULT factory D1-K53 generated=269868 survivors=1 largest_p=102620000 stop=AGENT 2026-12-18 21:42:30 +0400`
Census stopped by the agent after the CKPT at 102,620,000 (to free the one detached slot for the certificate queue, Sec. 2);
SUMMARY line in out/census.log: ordinary 5,902,826, supersingular 667, anomalous 242, err 0, D zeros {16,231, 32,667,367},
qv zeros {41, 167}, elliptic-Wieferich lists unchanged above 10^6 (none in (10^6, 1.026e8]), double-EW none.
Survivor = U_EW2 (a candidate, not a result). Killed: U_D, INVENT-A, all 269,865 controller shapes.
PENDING certificate queue pid 35501 log research/millennium/bsd/k53/fq_after/fastq.log, ascending from 63,577 (3,214 primes,
~2-5 min each), expect one "RESULT p=..." line per prime; the contiguous record moves only after the checker
(`python -I ../full/code/b210_fastq_check.py fq_after --write fq_after/certified_primes.txt`) and a re-tally. STOP: `touch fq_after/STOP`.
Note: if the main queue (pid 3633) resumes (disk >= 3 GB) it will recompute the same primes; stop one of the two.

## 6. Re-run (from $BSD/k53)
- Program A: `cc -O3 -o bin/k53_eds k53_eds.c`; census `nohup nice -n 15 ~/quantavane-engine/.venv/bin/python -I k53_factory.py 1000000000 50 &!`
- Program B' (any primes): `~/quantavane-engine/.venv/bin/python -I k53_Bp.py 16231 32667367 ...`; PARI check `python -I k53_B.py out/A_lt3000.txt`
- Red: `zsh k53_red.zsh` -> `RED-A1 planted a_p+2 primes=50 flagged=50`.
- Record: `nohup zsh fq_k53.zsh q54583.txt fq54583 &!` (~2 min), then `python -I ../full/code/b210_fastq_check.py
  ../full/runs/b210_20261216/fastq_main fq54583 --write out/certified_fastq_k53.txt`; congruence + contiguity `python -I k53_cmp.py`.

## 7. Self-referee
- Sec. 2 inherits Theorem 1 and the checker (refereed in B-II.8..B-II.14); the only new run is 54,583, identical code (sha pinned);
  the gate change in fq_k53.zsh touches no computation. A referee should re-run the checker and the contiguity script.
- The record statement depends on the queues covering every prime in (48,859, 63,587]: verified by the gap check (REF-GAP, A3) (earlier text: b214 tally, queue =
  all primes) and by the checker's range with not_certified = [].
- Sec. 3 is fitted, not derived; the fit is over 81 shapes and one shape fits 1,342/1,342 (no overfitting at that count).
- A1's "infinitely many regulator-Wieferich primes" is a heuristic, labelled; the new zero 32,667,367 is a two-program fact.
- factory event labels: "EW2" is used both for P2 events and for double events (naming clash); the CKPT field ew2=[] (double
  events) is the authoritative one and is empty, so every EW2 line in out/events.tsv is a P2 event.
