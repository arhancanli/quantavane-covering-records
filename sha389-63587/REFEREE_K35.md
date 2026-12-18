# REFEREE K-35 (fresh, adversarial), 17 Dec 2026 09:41 +0400

Claim: claims/2026-12-17-k35-b3-16231-criterion-one-step-overconvergent.md (Theorem K35-A; PS1 method; kit for p = 16,231).
I did not write K-35. Kit runs (k35/runs/ps1_16231) and certR16231 were only read (tail), never touched.

## VERDICT: ACCEPT WITH FIXES
Theorem K35-A (i)-(v) is correct as stated. Lemmas A-D are correct. The small-prime numbers are reproduced by fully
independent code. Nothing about Sha(389a1)[16231] is proved yet; the claim says so too. Fixes F1-F5 below; F1 must be
made before the kit's final verdict line is trusted.

## 1. The key question: exponent bookkeeping (my own derivation)
Read first-hand (SW 2007 draft, sw.txt): eq. (6) h_p = 2 log_p(sigma_p(t)/e), sigma_p in Z_p[[t]]; Sec. 4.4 Reg_gamma;
Thm 3 (Schneider, Perrin-Riou): ord_T f_E >= r, with equality iff Reg_p != 0 and Sha(p) finite, and then
v(f_E^*(0)) = v(eps_p * prod c_v * #Sha(p) * Reg_gamma / #E(Q)(p)^2); Kato's Thm 5: L_p = f_E * d, d in Lambda.
For 389a1 at p = 16,231 the factors eps_p, c_389 (= 1, since ord_389 Delta = 1), torsion are units, so
  v(#Sha(p)) = v(c_2) - v(Reg_gamma) - v(d(0))  <=  v(c_2) - v(Reg_gamma)   (once c_2 != 0; c_0 = c_1 = 0 exactly by (i)).
Integrality of Reg_gamma: I checked the argument (t(mP)/e(mP) = -A/B is a p-unit, sigma_p(t)/t is 1 mod p, so h_p(mP) is in
pZ_p; pairing in pZ_p for p odd; v(Reg_p) >= 2; dividing by log_p(1+p)^2 (valuation 2) leaves Z_p). Note: the draft's
text extraction shows "kappa(gamma)^r" (the log_p symbol is lost in the text); either way Reg_gamma is integral, so the
argument does not depend on this.
So v(c_2) = 1 gives Sha(p) = 0 by TWO routes:
 (a) no regulator input: v(#Sha) <= 1, and #Sha(p) is a square (Cassels-Tate alternating, finite by Thm 3) -> 0;
 (b) with D(16231) = 0 (K-34, refereed): v(Reg_gamma) >= 1, so v(#Sha) <= 0 directly; Cassels not needed.
This is an equality to 0, not only a bound. v(c_2) = 1 also forces v(Reg_gamma) = 1 and d(0) a unit.
Kato's direction: f_E | L_p is exactly the direction that bounds Sha from above. Correct.
Hypotheses at 16,231 (checked by my own point count): a_p = 128 (ordinary; a_p != 1 mod p, non-anomalous;
#E(F_p) = 16,104 prime to p); p does not divide 389; rho-bar surjective (Mazur: no Q-isogeny of degree > 163; Serre:
semistable -> surjective or reducible), so Kato's integral divisibility (Thm 17.4, image contains SL_2(Z_p)) applies.

## 2. Normalisation (the adversarial direction)
Needed: table = kappa * (Neron-normalised symbols) with v_p(kappa) <= 0. Argument (add to the claim, F4): rank 2 gives
[oo -> 0] = 0; for prime N every cusp is 0 or oo, so every {oo -> r} is a value on H_1(X_0(389), Z); the curve is optimal
with Manin constant 1, so H_1(X_0(389), Z) -> H_1(E, Z) is onto and the plus values generate Omega^+ Z (up to 2). The table
is primitive (my independent primitive table equals it up to sign, below), so kappa is a power of 2: v_p(kappa) = 0.

## 3. Independent recomputation (checks/chk_k35_ms.py, log checks/chk_k35_ms.log; red chk_k35_ms_red.log)
Own modular symbols for Gamma0(389) from Manin symbols (P^1(Z/389), S/T relations, plus quotient) and Merel Heilbronn
matrices T_2, T_3, T_5 imposed; exact linear algebra mod 2^61-1, rational reconstruction; nullity 1; T_7, T_11, T_13 checked
(0 failures, not imposed). Then plain level-p^4 Riemann sums of the MTT measure (c_j mod p^3). No shared code or table.
  p:            5    7    11   13   17    19    23
  c0, c1 mod p^3 = 0, 0 at all seven.
  c2 mod p^2 (mine): 2, 32, 37, 7, 178, 212, 36  = MINUS the claim's 23, 17, 84, 162, 111, 149, 493 at all seven
  (global sign = orientation of {oo -> r}; one constant lambda = -1 at every prime).
  c2 mod p^3 (mine, for later): 27, 130, 158, 345, 3068, 2378, 5855.
Red (one class value +1, breaks the eigen-symbol): Hecke checks fail (80/142/158 bad), c0, c1 != 0 at all seven, lambda fits
none. A level-p^2 sum alone gives c2 mod p only (matches c2 mod p; confirms one extra digit needs first moments/level p^3).
Re-run: ~/quantavane-engine/.venv/bin/python -I research/millennium/bsd/checks/chk_k35_ms.py [red]   (40 s, < 100 MB).
Lemma A-D: re-derived line by line (U phi_alpha = alpha phi_alpha; equivariance mod p uses C = 0, AD = 1 mod p and integral
moments; Lemma C error term p*int/alpha and the V part alpha^-2 phi * p(p-1)/2 vanish mod p; Lemma D Taylor: delta =
p x/(b u) + O(p^3), delta^2/2 = O(p^2), f_2' = s - 1/2 integral for p odd). Correct. PS1 code spot-read: alpha verified mod
p^2, products below 2^63 (i128 where needed).

## 4. c_2 == 8 eps D(p) mod p
Not a theorem: Thm 3 gives valuations only; the exact congruence is the MTT p-adic BSD formula mod p (with d(0) == 1).
It holds at 73/73 primes on the claim's data; my c_2 = -theirs, so it holds for my sign with -8. 8 = 2^2 (factor 2 in SW's
h_p, squared in the determinant) x 2 (Omega_E = 2 Omega^+, Delta > 0) is the plausible source; not derived here, not load-bearing.

## 5. Fixes
F1 (kit, required): the final awk prints DECIDES even if c2 mod p != 0. With D(16231) = 0 (K-34), c2 mod p != 0 is a
   contradiction (Thm (v)) and must print FAIL/INCONSISTENT, not DECIDES.
F2 (kit/claim): the running kit has 4 parts (part_0..3, "part k/4"), not 8: the final step is `kit_16231.zsh final 4`
   (final 8 stops with "only 4/8"). Correct Sec. 5.
F3 (claim): add the two-program condition to the decision text (Sec. 5): PS1 and certR16231 must agree on c2 mod p^2.
F4 (claim): replace "normalisation inherited" by the H_1 / optimal-curve / Manin-constant argument of Sec. 2 above.
F5 (claim, minor): state route (b) (D = 0 makes Cassels unnecessary when v(c_2) = 1); label c2 == 8 eps D as MTT-conjectural.

## 6. Exactly what must be shown for "Sha(389a1)[16231] = 0" to be a theorem
1. k35/runs/ps1_16231: 4 RESULT lines; `final 4` prints `PS1 16231 128 0 0 c2 m0mismatch 0 ...` with
   c2 = 16231*k, 1 <= k <= 16230 (c0 = c1 = 0 mod p^2, m0mismatch = 0, c2 == 0 mod p, c2 != 0 mod p^2).
2. certR16231 (level-p^3 Riemann sums, independent algorithm, same table and sign) ends with the same c2 mod p^2 (and
   c0 = c1 = 0 mod p^2).
3. Fixes F1-F4 in the claim; a fresh referee of the updated claim. Then Thm K35-A(iii) gives Sha(389a1)[16231^oo] = 0.
If c2 == 0 mod p^2: need c2 mod p^3 != 0 (Thm (iv), uses D = 0) by two programs.
