# REFEREE K-36 (fresh, adversarial), 17 Dec 2026 (started 10:13 +04)

Claim: claims/2026-12-17-k36-b3-16231-second-program-hecke-coset.md (second program HC, k36/k36_hc.c; value at p = 16,231).
I did not write K-36 or K-35. The PS1 kit (k35/runs/ps1_16231) was only read (tail), never touched: 4 START lines, no RESULT yet.

## VERDICT: ACCEPT WITH FIXES (fixes are text only; no code change needed)
k36_hc.c computes exactly c_0, c_1, c_2 mod p^2 of the MTT L_p(389a1, T) (Teichmueller branch 0, gamma = 1 + p, unit root alpha,
Omega^+-normalised plus symbol). It is algorithmically independent of PS1; the one shared input (the table) is now verified
first-hand by a third method (period integrals, Sec. 3). My re-run at p = 16,231 reproduces it exactly: HC 16231 128 0 0 46047347 tpmismatch 0 (c2 = 16231 x 2837 mod p^2, v_p(c2) = 1).
Status of the target: NOT yet a theorem. It becomes one (Thm K35-A(iii) => Sha(389a1)[16231^oo] = 0) as soon as the
unmodified k36/final_16231.zsh prints ACCEPT, i.e. PS1 gives the same (0, 0, 46,047,347). HC alone is one program; the lab's
two-program rule needs PS1. No further mathematical referee is needed for that step; only a check that ACCEPT came from the
unmodified scripts (sha256 of the table below; final_16231.zsh, k35_ps1.c, k36_hc.c as committed).

## 1. Line-by-line reading of k36_hc.c (my own derivations)
- br (lines 35-41): pieces g_k = [h_k, e h_(k-1); k_k, e k_(k-1)], e = (-1)^(k-1), det 1, g_k(0 -> oo) = (h_(k-1)/k_(k-1) -> h_k/k_k);
  telescopes to (oo -> n/m); phi of a piece depends only on Gamma0(389) g_k = class of the bottom row (k_k : e k_(k-1)). Correct.
- Tab (77-81): gamma_y delta_s (0 -> oo) = (s/(ys + p) -> 1/y); y = N: (-p/s -> 0); delta_oo: (0 -> 1/y), resp. (oo -> 0). Correct.
- Lemma H2 / piece() (94-98): M_t delta_s^-1 = [A+tC, (B+tD-s(A+tC))/p; pC, D-sC], det 1; inverse map t = (B - sA)/(sC - D)
  = -A/C - 1/(C^2 (s - D/C)) (uses AD - BC = 1); t(oo) = -A/C; C == 0 mod p: t = (sA - B)/D. Class of (pC, D - sC) scales with
  (C, D) mod N, so F_x is well defined. Code: hit = H0 - F(z) + F(oo), st = -(A/C) hit - Conv(z)/C^2. Correct.
- Lemma H1: nu Z_p-valued, y - t in pZ_p, the alpha^-1 V-part gives alpha^-2 phi(pi) p(p-1)/2 == 0 mod p. Correct.
- Assembly (100-125): mu restricted to b + p^2 Z_p, pulled back by y, equals alpha^-2 nu_(oo -> b/p^2) (checked from the
  definitions). s(x) = s(b) + p y/(b u) + O(p^3), u == 1 mod p; binom(s(x), 2) = f_2(b) + p (2 s(b) - 1)/2 * y/b mod p^2. Code
  matches term by term. s(b) (lines 44-51): b = b0(1 + p v), log(1+pv)/p = v - p v^2/2 mod p^2, ratio of logs of (p-1)-th powers
  = log<b>/log(1+p): correct (Teichmueller branch 0). alpha: fixed point of a - p/alpha, error x p per step, checked mod p^2.
- Overflow audit at p = 16,231: all products < p^4 = 6.9e16 or done in int128; convolution accumulator < p^3 = 4.3e12 in u64;
  uint16 storage of residues valid for p < 65,536. No size-dependent branch. T_p identity on every ball (tpmismatch) checks the
  class/coset machinery at the target prime itself.
- Independence: no #include or shared source with k35 (grep). Shared: the table (Sec. 3) and the MTT definition + Taylor step,
  which I re-derived above and which the in-file plain Riemann-sum mode checks with no moments at all.

## 2. My runs (own build of k36_hc.c in scratch, cc -O3)
- p = 5, 7, 11, 13: all = brute (m1mismatch 0) = riem: c2 = 23, 17, 84, 162 (= minus the K-35 referee's 2, 32, 37, 7 mod p^2:
  23+2 = 25, 17+32 = 49, 84+37 = 121, 162+7 = 169. Sign: orientation).
- p = 211, 1009: c2 = 18877, 558517 (= the claim's PS1 values).
- Reds (all change c2): a_p -> a_p + p (alpha changed mod p^2 only): c2 = 12969 (211), 146845 (1009), c0 = c1 = 0, tpmismatch 0,
  so the p^2 digit really depends on alpha; a_p -> a_p + 1: tpmismatch 35142 / 827852, c1 != 0; table phi[5] + 1: c0, c1 != 0,
  tpmismatch on almost every ball.
- p = 16,231 (own build, 10:19-10:28 +04, load ~65): HC 16231 128 0 0 46047347 tpmismatch 0 nballs 263429130; 180.6 CPU-s, 543 s wall,
  max RSS 53 MB. 46047347 = 16231 x 2837 < p^2: c0 = c1 = 0, c2 == 0 mod p, c2 != 0 mod p^2. Identical to k36/runs/hc_16231_all.log.

## 3. Independent check of the INPUT table (checks/chk_k36_ms.py, log checks/chk_k36_ms.log; red chk_k36_ms_red.log)
New method, no Manin symbols, no shared code: a_n (n <= 56,026) from point counts of y^2 + y = x^3 + x^2 - 2x; for each of the
390 classes a small SL2(Z) representative; every cusp value <r> = 2 pi i int_(i oo)^r f dz computed as sum a_n/n (e(n gamma z0)
- e(n z0)) with gamma in Gamma0(389), gamma(0) = r (valid since {oo, 0} = 0, rank 2); Omega^+ = pi/AGM(sqrt(e1-e3), sqrt(e1-e2))
= 2.490212560855 (Omega_E = 4.980425121710, = LMFDB's real period 4.98042512171011). Result: table[x] = Re<.>/Omega^+ with
lambda = +1.000000000 at ALL 390 classes, max deviation 5.7e-14, gcd 1, values -2..2. Red (phi[5] + 1): TABLE-MISMATCH.
sha256(sha389_A_table.txt) = 24456581e1b48b3c96114d00cb90ee096ab27f429bb7f9adbb318580468dbe0a. With the K-35 referee's
Manin-symbol table (equal up to sign) the table is now confirmed by two independent methods. 1.7 CPU-s, 41 MB.

## 4. Normalisation (the adversarial direction)
Sec. 3 shows directly: [r] = Re(2 pi i int_(i oo)^r f dz)/Omega^+ with Omega^+ the least real period of the NERON differential
dx/(2y+1). That is the MTT/Stein-Wuthrich normalisation of lambda^+ exactly (orientation sign +1 for (oo -> r)), so L_p here =
the Omega^+-normalised MTT L_p, = 2 x the Omega_E-normalised one: factor 2, a unit at 16,231. Manin constant: first-hand,
Cesnavicius, "The Manin constant in the semistable case", Compositio Math. 154 (2018) 1889-1920, arXiv:1703.02951, abstract:
"We prove the Manin conjecture for semistable E" (389 prime, so semistable: c = 1 for the optimal curve); LMFDB 389.a1:
Gamma0-optimal, class of size 1, Manin constant 1. The numbers of Sec. 3 independently give span{Re<r>} = Omega^+ Z, i.e. c = 1
given the claim's Sec. 6.1-6.2. Every factor (sign, 2, c, alpha, log_p(1+p)/p) is a p-adic unit: v_p(c_2) is unchanged.

## 5. Fixes (text only)
G1: Sec. 6.5: replace the second-hand Mazur/ARS step by Cesnavicius 2018 (above) and the period-integral check of Sec. 3;
    the ARS statement as quoted ("p | c => p^2 | N or p | m_E") was not verified by me: drop it.
G2: Sec. 6.6: the sign is now fixed first-hand: the table equals +Re<r>/Omega^+ for <r> = 2 pi i int_(i oo)^r f dz.
G3: Sec. 4 independence: add "table verified by period integrals (checks/chk_k36_ms.py)".
G4 (recommended): final_16231.zsh should check the table's sha256 above before printing ACCEPT.

## 6. Re-run
~/quantavane-engine/.venv/bin/python -I $BSD/checks/chk_k36_ms.py \
  $BSD/full/runs/sha389_20261125/sha389_A_table.txt [red]     (6 s, 41 MB)
HC: see the claim Sec. 8.
