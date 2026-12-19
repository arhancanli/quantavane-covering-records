# Internal referee report K-57, excerpt (19 December 2026)

Only the parts about the census and the regulator statement are kept (verdicts 1-2, sections 1-3, the publishable wording
and the re-run lines). Internal file names refer to the lab's working folders; the folders here use the same names.

## VERDICTS
1. Thm K57-F (census to 2e8): ACCEPT WITH FIXES (F1, F2). Confirmed by own program and by re-running Program 2 in full.
2. Cor K57-S (Schneider non-degeneracy below 2e8 except 32,667,367): ACCEPT WITH FIXES (F3, F4). Correct, but it proves nothing about
   Sha by itself; the 16,231 digit is now two sources (PARI + Stein-Wuthrich 2013), and 16,231 is PRIOR ART.

## 1. What D(p) = 0 means (re-derived)
MST height: for Q = mP in E^1(Q_p) (m = #E(F_p), P integral, c_l = 1 everywhere so d(Q) = psi_m(P)), h_p(Q) = (1/p) log_p(sigma(Q)/d(Q)).
Write x(Q) = A/d^2, y(Q) = B/d^3 (A = phi_m, B = omega_m); t = -x/y, sigma = t + (a1/2)t^2 + O(t^3) and a1 = 0, so sigma/d = (-A/B)(1 + O(p^2)).
From the curve equation B^2 == A^3 mod p^2 (d^2 == 0), so (A/B)^2 == 1/A and log_p(sigma/d) == (1/2) p q_p(A) mod p^2. Since
A = x psi_m^2 - psi_{m-1}psi_{m+1} == -psi_{m-1}psi_{m+1} mod p^2, h_p(P) = h_p(Q)/m^2 == q_p(-psi_{m-1}psi_{m+1})/(2m^2) mod p up to a fixed
unit normalisation. So h is the first p-adic digit of the cyclotomic height, D = det of the height matrix mod p, and (heights in Z_p for
non-anomalous p, p >= 3) Reg_p/p^2 in Z_p with Reg_p/p^2 == 4D mod p in PARI's normalisation. D(p) = 0 <=> v_p(Reg_p) >= 3: "p divides the
normalised p-adic regulator". It is independent of m (any m with mP in E^1; own check with 3m) and of the basis up to F_p^*-squares.
Own checks (ref57.log): psi_n(P)^2 = exact denominator of x(nP), n = 2..24, four points: 0 mismatches; det(ellheightmatrix[P1,P2]) =
0.152460177943144 = LMFDB regulator (P1, P2 a basis); PARI ellpadicregulator (E2-based, not Lemma FQ) vs own 4D:
`PADICREG p=1009, 5003, 10007, 16223, 30011: v_p = 2 and Reg/p^2 mod p = 4D (5/5); p=16231: v_p=3, 4D=0`. (p = 60013 overflowed 350 MB.)
Link to nu(p): with D != 0, K56-T(d) gives Sha(p) finite <=> nu(p) = 1 <=> ord_T L_p = 2 (correct; REFEREE_K55_K56 B5).

### What K57-S really implies about Sha (answer to check 1)
Unconditionally: NOTHING about the finiteness or size of any Sha(389a1)[p^oo]. Precisely, for admissible p (p >= 5, != 389, rho-bar_p
surjective by A-F5 of REFEREE_K55_K56): Kato (char X | L_p) + Schneider/Perrin-Riou give ord_T char(X) >= 2 with equality iff Sha[p^oo] is
finite AND Reg_p != 0. K57-S removes the second condition, so for these p: Sha[p^oo] finite <=> ord_T char(X) = 2 <=> (Skinner-Urban)
ord_T L_p = 2; and then the p-adic BSD leading term has v_p = v_p(#Sha[p^oo]) (v_p(Reg_p) = 2), so Sha[p] = 0 <=> the normalised T^2-
coefficient of L_p is a p-adic unit. The direction "ord_T L_p = 2 => Sha[p^oo] finite" needs only Kato and does NOT need K57-S. So K57-S
turns each p into one computable coefficient of L_p (exactly Stein-Wuthrich's method, Thm 12.3), but that coefficient is not computed for
any p > 63,587. At 32,667,367 the regulator may vanish (v_p >= 3; non-vanishing open).

## 2. Recomputation (check 2)
Own program ref57.py: Python big integers, memoised EDS recursion mod p^2 (initial psi_3, psi_4 from the b-invariant formulas, checked
against exact denominators), a_p from PARI ellap, pairing by TWO routes: (h(P1+P2) - h1 - h2)/2 as the lane, and the parallelogram law
(h(P1+P2) - h(P1-P2))/4 with P1 - P2 = (4,8), points the lane never uses. Seeded sample (random.Random(20261219), 200 primes in
(102,620,000, 200,000,000]) + 16,223, 16,231, 32,667,367:
`RESULT REF-K57 own-D primes=203 admissible=203 zeros=[16231, 32667367] parallelogram_mismatch=0 multiple3m_mismatch=0`
`RESULT REF-K57 cmp primes=203 prog1_disagree(h1,h2,h3,D)=0 prog2_disagree=0 prog2_ap_disagree=0 refD_zeros=['16231', '32667367']`
(Program 2 = k57_jac.c compiled by the referee from source; Program 1 = k53/bin/k53_eds with PARI a_p; h1, h2, h3, D equal digit for digit.)
The 10 declined primes: `RESULT REF-K57 flagged n=10 admissible=10 Dzero=0` (own code; note a_p of the 8 flag=8 primes, e.g. 116,750,587:
a_p = -1628, differs from the a printed in the FLAG line, which is a placeholder when BSGS aborts; harmless, F2).
Full re-run of Program 2 on (102,600,000, 2e8] by the referee (8 chunks, 04:53:54-04:56:42): primes 5,176,287 (= primepi difference,
own PARI), ordinary 5,175,972, super 228, anom 77, fail 10, amb 0, no DZERO; all 8 chunk checksums identical to k57/out/census_*.txt.
Program 1 log k56/out/fac2e8/factory.log: `SUMMARY reached=200000000 primes=11078934 ... D_zeros=[16231, 32667367]`.
Shared-blind-spot audit: Program 2's group law (slopes 3x^2+2x-2 over 2y+1; x3 = l^2 - 1 - x1 - x2; y3 = l(x1-x3) - y1 - 1), BSGS
completeness (unique (g, +-j) representation, x-collision abort), ladder identities (psi_{2k+1} = -(x_{k+1}-x_k) psi_k^2 psi_{k+1}^2,
psi_{2k} = psi_k^4 psi_2(kP), psi_{k+2} = -psi_{k+1}^2 (x_{k+1}-x_1)/psi_k) and 128-bit ranges (p^2 < 2^56) are correct. The two lane
programs share only Lemma FQ, P3 = (1,0) and the normalisation 1/(2m^2); the formula is now checked against PARI's E2-based regulator
(5 primes + 16,231), P3 against PARI elladd, and the pairing by a different point (P1 - P2). No shared bug found.

## 3. Prior art (check 3) - the key finding
- p = 16,231 IS KNOWN: Stein-Wuthrich 2013, Theorem 12.3: Sha(389a)[p] = 0 for all 5,005 good ordinary p < 48,859 except 16,231;
  Remark 12.4: "For the prime p = 16,231, we have ord_p(Reg_p) = 3 instead of 2 = rank(E)." So v_p = 3 at 16,231 is a published value
  (their code, independent of PARI) and the first regulator-divisible prime of 389a1 is theirs. The lab knew this (NOTES Track M; K-35, K-36)
  but K-57 does not cite it.
- Harvey 2008: no 389a table, no divisible-regulator primes (full text grepped for 389/16231/regulator).
- 32,667,367: no hit (exact-number web search; SW stop at 48,859; Harvey none). MST 2006, Balakrishnan-Ciperiani-Stein, Balakrishnan-
  Mueller-Stein and LMFDB not checked first-hand (LMFDB lists p-adic regulators only for small p). Related, not 389a1: arXiv 2609.08431
  (Sept 2026) scans primes for p-adic regulator valuations of rank-two CM curves.
- Verdict: the census on [48,859, 2e8] and the prime 32,667,367 are NEW as far as checked (3 sources first-hand/grepped, 2 not reached).

## Publishable (data note on K57-F + K57-S)
Yes, as a short computational note, after F1-F4, with 16,231 credited to Stein-Wuthrich. Wording:
"Let E = 389a1 (rank 2). For every prime 5 <= p < 2*10^8, p != 389, of good ordinary non-anomalous reduction, the normalised cyclotomic
p-adic regulator Reg_p(E)/p^2 is a p-adic unit, except for p = 16,231 (Stein-Wuthrich 2013: ord_p Reg_p = 3) and p = 32,667,367 (new:
ord_p Reg_p >= 3). Hence Schneider's non-degeneracy conjecture holds for E at all these primes except possibly 32,667,367. Method: the
first p-adic digit of the Mazur-Stein-Tate height via Fermat quotients of division values mod p^2; two independent programs (elliptic
divisibility sequence; group-law ladder with baby-step giant-step a_p) and an independent recomputation at 203 primes, checked against
PARI's p-adic regulator for p <= 30,011. Two such primes below 2*10^8 against a heuristic expectation sum 1/p ~ 2.5." No claim about Sha
may appear in it beyond: "for these p, Sha(E/Q)[p^oo] is finite iff ord_T L_p(E,T) = 2." Tier: computer-assisted, internal referee.

## Re-run (from ref_k57; P = python3)
`nice -n 15 $P -I ref57.py ref57_rows.txt > ref57.log` (~1 min) | `cc -O2 -o k57_jac ../k57/k57_jac.c; awk '{print $1}' ref57_rows.txt |
./k57_jac list > prog2_rows.txt; awk '{print $1,$2}' ref57_rows.txt | ../k53/bin/k53_eds > prog1_rows.txt; python3 -I cmp57.py` |
`$P -I flag57.py` | full census: k57/run_census.zsh with the referee-compiled binary (3 min, 8 chunks, checksums as above).
