# REFEREE B-II.12 (fresh, adversarial; 16 Dec 2026 02:35 +0400, `date` checked)

Claim: claims/2026-12-16-b2-12-ss-regulator-fq.md (Lemma SS-FQ: at supersingular p >= 7, Theorem 2's r0 == 4 D(p) mod p).
Referee did not write B-II.12 and did not referee B-II.6/B-II.7. No edits to claim, code or runs; ss2_main run untouched.

## VERDICT: ACCEPT WITH FIXES (fixes are expository / checker tightening; none changes a number).
The ss2_20261216/ss2_main results MAY count, prime by prime, when code/b212_ss2_check.py prints CERT with sources pinned
(H, G under the REFEREE_B210 fixes, valid above 65,536; D_A = D_B; r0 = 4D != 0; T2 != 0), plus the usual coordinator step.

## (1) Proof, line by line
- Definition of r0. Reg = (Y omega - X eta)/lg^2, Y = det f, X = det(f - g) - Y (the formal determinant of the D_p-valued
  Gram matrix, g rank one, so the eta^2 term vanishes). Correct.
- Step 1 (f mod p^2). (t/d)^2 = (1/a)(1 + O(p^2)) because t^-2 = x(1 + 1/x - 2/x^2 - y/x^3) and v(1/x) >= 2; with
  a == -psi_{m-1} psi_{m+1} mod p^2 (x psi_m^2 == 0 mod p^2 since p | psi_m), log(t/d) == -(1/2) log a == (p/2) q_p(a).
  m = p + 1 = #E(F_p) (a_p = 0, Hasse, p >= 5) puts mP in E_1; (m +- 1)P are NOT in E_1 (gcd(p+1, p) = gcd(p+1, p+2) = 1 and
  P1, P2, P1+P2 are integral), so a is a unit. Lowest terms (Ayad) needs non-singular reduction everywhere: c_389 = 1, OK.
  f(P) = f(mP)/m^2 == -2p h(P), Gram -2p(h-Gram), Y == 4p^2 D mod p^3. Correct.
  GAP (minor): the sigma bound "O(n/(p-1) + log_p n)" is not a proof. FIX 1: write log(sigma/t) as a series in t:
  -(log sigma)'' = x(t) + c in z, dz = omega(t) dt, x in t^-2 Z_p[[t]], omega in Z_p[[t]] (minimal model, p >= 5); two
  integrations divide the t^n coefficient by at most p^(2 log_p(n+1)), so each term has v >= n - 2 log_p(n+1) >= 2 for n >= 2,
  p >= 7 (z/t = 1 + t^2/3 + t^3/2 + ... likewise). The conclusion holds; also confirmed numerically below.
- Step 2 (v(g) >= 2), Step 3 (v(X) >= 3): correct.
- Step 4: phi(omega) in pD (Mazur), phi^2 = -p; v in Fil^1 + pD would give phi(v) = -omega in pD, contradiction, so
  v(Fr21) = 1. Correct.
- Step 5: what is needed is v(w Fr11) = v(X) - 2 - v(Fr21) + v(Fr11) >= 3 - 2 - 1 + 1 = 1. Correct; u == Y/lg^2 == 4D.
- Robustness (new): mod p the omega-coordinate is the SAME in the bases (omega, eta) and (omega, F omega), for either
  row/column reading of ellpadicfrobenius (both corrections have v >= 1; verified below: u_col = u_row = Y/lg^2). So the
  lemma does not depend on which basis PARI's ellpadicregulator uses. FIX 3 (optional): say so in the claim.
- Hypotheses: E(Q) = Z P1 + Z P2 (index 1), trivial torsion, c_389 = 1, p != 389, p >= 7. No condition on p dividing an
  index or Tamagawa number beyond these; (#E~(F_p)[p])^2 = 1 since p does not divide p + 1.

## (2) Independent computations (own code, scratch: /private/tmp/claude-501/s/451393523677/scratchpad/chk/)
- chk_ssfq_main.py: division polynomials by an 8-term elliptic-net window (double-and-add, O(log p)), different from
  D_A (memoised top-down) and D_B (linear sweep); exact self-test vs Fraction group law, m <= 12, 4 points: bad = 0.
  D at all 28 supersingular p < 10^5 IDENTICAL to runs/ss2_20261216/D_A.log (D and 4D columns); polarisation via
  P1+P2 and via P1-P2 agree, parallelogram law holds mod p at all 28. Red: D(58,631) + 1 detected.
- chk_ssfq_pari.py (PARI ellap, cypari2 venv): supersingular p < 10^5 = the same 28 primes.
  At 107, 599, 1049, 2957: PARI ellpadicregulator[1]/lg^2 == own assembly from ellpadicheight + ellpadicfrobenius
  == 4D (43, 571, 101, 205); v(f) = 1, v(g) = 2, v(X) = 3, v(Fr11) = v(Fr21) = 1, v(Fr12) = 0, M^2 = -p I;
  f11/p == -2h1, f22/p == -2h2, f12/p == -2<P1,P2> mod p (Step 1 verified against PARI's definition).
- chk_ssfq_td.py: Q = (p+1)P by Jacobian group law on the short model mod p^8: (t/d)^2 a == 1 mod p^2 with d = psi_m,
  a = phi_m from my net, for P1, P2, P1+P2 at 107, 2957, 58,631, 94,343 (v(t) = v(d) = 1); red a + p FAILS everywhere.

## (3) Certificate condition
r0 is in Z_p (u = Y/lg^2 - w Fr11, both integral), and 4 is a unit, so "S = T2/r0 a unit" <=> T2 != 0 and D != 0 mod p.
The checker must require: p prime, p != 389, a_p = 0 (own), T from two programs equal (H = G, exactsum 0), T2 != 0,
D_A = D_B, r0 = 4D recomputed != 0, sources pinned. b212_ss2_check.py does all of this (T0 = T1 = 0 is an extra sanity check).
FIX 2: the checker admits p >= 5 while the lemma is stated for p >= 7; require p >= 7 (no effect: a_5 != 0).
T_j does not involve a_p (certificate claim sec. 0), so H, G apply unchanged; above 65,536 only H + G are valid (REFEREE_B210).
Observed (read-only): ss2_main 58,631 COMPLETE, T2 = 11,016, r0 = 5,508, S = 2.
