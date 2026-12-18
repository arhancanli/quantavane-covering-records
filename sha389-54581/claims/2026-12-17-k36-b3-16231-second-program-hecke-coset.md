# K-36 (D1, LEFT B3): a second, independent program (Hecke-coset convolution, HC) for c_2 mod p^2 of L_p(389a1, T); fixed final step; normalisation (17 Dec 2026)

Status: CERTIFIED 18 Dec 2026 (13:23-13:32 +04). REFEREE_K36.md: ACCEPT WITH FIXES; text fixes G1-G3 applied below (18 Dec);
G4 (sha256 check inside final_16231.zsh) deliberately NOT applied, because the referee required the final script to run unmodified;
instead the table's sha256 was checked separately (18 Dec 13:3x): 24456581e1b48b3c96114d00cb90ee096ab27f429bb7f9adbb318580468dbe0a,
equal to REFEREE_K36 Sec. 3. k36/final_16231.zsh, k35/k35_ps1.c and k36/k36_hc.c are unchanged since commit 989563de3d
(`git diff --stat 989563de3d -- <these three>` is empty). The unmodified final step printed (k36/runs/verdict_16231.log):
  PS1 16231 128 0 0 46047347 m0mismatch 0
  ACCEPT: v_p(c2) = 1 (c2 = 16231 * 2837 mod p^2), PS1 and HC agree on c0, c1, c2 mod p^2  =>  Sha(389a1)[16231^oo] = 0 by Thm K35-A(iii)
Certified statement: Sha(389a1/Q)[16231^oo] = 0. Computer-assisted (two independently written programs, PS1 = k35/k35_ps1.c and
HC = k36/k36_hc.c, agree on c_0, c_1, c_2 mod p^2); internal referees REFEREE_K35.md and REFEREE_K36.md (both ACCEPT WITH FIXES);
not peer reviewed. Logs: k36/runs/{verdict_16231.log, ps1_final_16231.log, hc_16231_all.log, watch_final_16231.log},
k35/runs/ps1_16231/part_*.log. With it: Sha(389a1)[p^oo] = 0 for every prime p <= 54,581 and every supersingular p < 100,000 (Sec. 9).
The status text below is kept as written on 17 Dec (before the verdict).

Status as written 17 Dec (superseded by the lines above): PENDING fresh referee. Tiers, plainly:
- Sec. 3 (Lemmas H1-H4, the HC method): elementary, full proofs here. Method-level novelty only (T_p coset permutation turns
  the first moments mod p of the MTT measure into (N+1) cyclic convolutions over Z/p). Not a new theorem about Sha.
- Sec. 4: Tier-5 computations (validation at 74 + 4 primes, two in-file cross-methods, the referee's program, reds).
- Sec. 5: the p = 16,231 value of the second program: HC gives c_0 = c_1 = 0 and c_2 = 46,047,347 = 16,231 x 2,837 mod p^2,
  i.e. v_p(c_2) = 1 BY THIS PROGRAM ALONE (one run, tpmismatch 0). Not yet a theorem: needs PS1's matching value + fresh referee.
- Sec. 6: normalisation argument (referee fix F4); the Manin-constant citation is SECOND-HAND this step (two fetches timed out). [18 Dec, G1: now first-hand, Cesnavicius 2018 + period integrals; see 6.5.]
- Nothing about Sha(389a1)[16231] is proved by this file alone: the verdict needs the PS1 kit's final line AND this
  program's value to agree, via k36/final_16231.zsh (Sec. 7), then a fresh referee.

E = 389a1: y^2 + y = x^3 + x^2 - 2x, N = 389 (prime), rank 2. p = 16,231: a_p = 128, good ordinary, non-anomalous; D(16231) = 0 (K-34).
Theorem K35-A (refereed correct, REFEREE_K35.md): c_0 = c_1 = 0; v_p(c_2) = 1 => Sha(389a1)[p^oo] = 0; c_2 == 0 mod p is forced at 16,231.

## 0. Intuition
c_2 mod p^2 needs, on every ball b + p^2 Z_p, the mass (mod p^2) and the first moment (mod p) of the MTT measure. The mass is
a classical symbol. The first moment is alpha^-1 sum_t t [(r + t)/p] at r = b/p^2: the U_p sum, weighted by t. Splitting the
path (oo -> b/p^2) into unimodular pieces g, the p matrices [1 t; 0 p] g are just the T_p cosets permuted by g: each equals
gamma delta_s with s a Mobius function of t (mod p) and gamma's class mod N depending only on g's class mod N and s. So the
weighted sum is sum_s t(s) F_x(s) with t(s) = -A/C - 1/(C^2 (s - D/C)): a constant times the plain sum plus a CONVOLUTION of
the table row F_x with s -> 1/s over Z/p. All first moments come from (N+1) = 390 convolutions of length p = 16,231, i.e.
1.0e11 integer multiply-adds (about 2.5 CPU-min), instead of 1.0e11 continued-fraction symbol evaluations (PS1, 3 CPU-h) or
p^3 = 4.3e12 level-p^3 symbols (Riemann sums). What does the work: Gamma0(N)-invariance of phi on paths, the T_p coset
decomposition, and the fact that only ONE extra p-adic digit is needed (so the first moment mod p suffices).
Extremal case: none (exact identity). Limits: first moments mod p only, hence c_j mod p^2 only (enough for Thm K35-A(iii)).
Units: [r] = primitive plus symbol, integer-valued; alpha the unit root; gamma = 1 + p; c_j in Z_p.
Toolbox: Manin continued fractions, Hecke T_p double coset (Hermite normal forms of determinant p), Gamma0(N)\SL2(Z) = P^1(Z/N),
the MTT distribution relation (K-35 Lemma A), Taylor expansion of binom(s(x), j) on balls, cyclic convolution over Z/p.

## 1. Statement
Theorem K36 (method). Let p >= 5 be a good ordinary prime for 389a1, alpha the unit root of X^2 - a_p X + p, and for r in Q
let [r] be the table plus symbol (phi(oo -> r), period 1, Gamma0(389)-invariant on paths). Then the program k36_hc.c computes
c_0, c_1, c_2 mod p^2 of L_p(T) = int_{Z_p^*} (1+T)^{s(x)} dmu(x), s(x) = log_p<x>/log_p(1+p), mu(a + p^n) =
alpha^-n [a/p^n] - alpha^-(n+1) [a/p^(n-1)], by the formulas of Lemmas H1-H4 (no other approximation).

## 2. Definitions used by the code
phi[x], x in P^1(Z/N) (index c d^-1 mod N, or N for d = 0): phi(g(0 -> oo)) for g in SL2(Z) with bottom row in the class x.
[n/m] = sum over the convergents h_k/k_k of n/m of phi[class(k_k, e_k k_(k-1))], e_k = (-1)^(k-1), k = 0, 1, ...
(piece g_k = [h_k, e_k h_(k-1); k_k, e_k k_(k-1)] in SL2(Z) sends 0 -> h_(k-1)/k_(k-1), oo -> h_k/k_k).
delta_s = [1 s; 0 p] (0 <= s < p), delta_oo = [p 0; 0 1]; gamma_y = [1 0; y 1] (y < N), [0 -1; 1 0] (y = N).
Tab[y][s] = phi(gamma_y delta_s (0 -> oo)) = [gamma_y oo] - [gamma_y (s/p)];  Tab[y][oo] = [gamma_y oo] - [gamma_y 0] (= phi[y], checked).
For x in P^1(Z/N) with canonical pair (C_x, D_x) = (x, 1) or (1, 0):
  F_x(s) = Tab[class(p C_x : D_x - s C_x)][s] (s < p),  F_x(oo) = Tab[class(C_x : p D_x)][oo],
  H0_x = sum_(s<p) F_x(s), H1_x = sum_(s<p) s F_x(s), Conv_x(z) = sum_(s != z) F_x(s) (s - z)^-1  (all mod p).

## 3. Proofs
Lemma H1 (first moment mod p from classical symbols). For a path pi let nu_pi(t + p^k Z_p) = alpha^-k phi_alpha(gamma_(t,k) pi),
phi_alpha(D) = phi(D) - alpha^-1 phi([p 0; 0 1] D) (K-35 Lemma A: a Z_p-valued measure, refereed correct). Then
  int y dnu_pi == alpha^-1 sum_(t<p) t phi([1 t; 0 p] pi)  (mod p).
Proof. y - t in p Z_p on t + p Z_p and nu_pi is Z_p-valued, so int y dnu == sum_t t nu(t + p Z_p) = alpha^-1 sum_t t phi_alpha([1 t; 0 p] pi).
The alpha^-1 part: [p 0; 0 1][1 t; 0 p] = p [1 t; 0 1] acts as the translation z -> z + t, phi is translation invariant, so it
contributes alpha^-2 phi(pi) sum_t t = alpha^-2 phi(pi) p(p-1)/2 == 0 mod p. QED
Lemma H2 (coset permutation). Let g = [A B; C D] in SL2(Z), M_t = [1 t; 0 p] g = [A + tC, B + tD; pC, pD], 0 <= t < p.
(a) If A + tC != 0 mod p, put s in [0, p) with s == (B + tD)/(A + tC). Then gamma := M_t delta_s^-1 = [A + tC, (B + tD - s(A + tC))/p; pC, D - sC]
    is integral (choice of s) of determinant det(M_t)/p = 1. (b) If A + tC == 0 mod p, gamma := M_t delta_oo^-1 = [(A + tC)/p, B + tD; C, pD] in SL2(Z).
(c) C != 0 mod p: t -> s is a bijection from {t : A + tC != 0} onto F_p minus {D/C}, with inverse t == (B - sA)/(sC - D) =
    -A/C - 1/(C^2 (s - D/C)) (using AD - BC = 1); the remaining t == -A/C goes to oo; s = D/C is not hit (B - (D/C)A = -1/C != 0).
    C == 0 mod p: A + tC == A != 0, s == (B + tD)/A is a bijection onto F_p with inverse t == (sA - B)/D.
(d) gamma's bottom row is (pC, D - sC) resp. (C, pD); its class in P^1(Z/N) depends only on the class x of (C : D) mod N and s
    (scaling (C, D) by a unit mod N scales the row), so phi(M_t(0 -> oo)) = phi(gamma delta (0 -> oo)) = F_x(s), using that phi
    on paths is Gamma0(N)-invariant and Gamma0(N) gamma is determined by the class of the bottom row.
Hence, with z = D/C:  sum_t t phi(M_t(0 -> oo)) == -(A/C) (H0_x - F_x(z) + F_x(oo)) - C^-2 Conv_x(z)   (C != 0 mod p),
                      sum_t t phi(M_t(0 -> oo)) == (A H1_x - B H0_x)/D                            (C == 0 mod p). QED
Lemma H3 (the table). delta_s(0 -> oo) = (s/p -> oo), delta_oo(0 -> oo) = (0 -> oo), so Tab is a difference of two values of [.]
as in Sec. 2; it does not depend on the choice of gamma_y within Gamma0(N) gamma_y. QED
Lemma H4 (assembly). For a unit b mod p^2, (oo -> b/p^2) = sum_k g_k(0 -> oo) (convergents, a_0 = 0), so by Lemma H1, H2 and
linearity m1(b) := int y dnu_(oo -> b/p^2) == alpha^-1 sum_k [sum_t t phi([1 t; 0 p] g_k(0 -> oo))] mod p, each bracket from
Lemma H2 with g_k's own (A, B, C, D) mod p and class mod N (no Gamma0(Np) representatives). On b + p^2 Z_p, x = b + p^2 y,
s(x) = s(b) + p y/(b u) + O(p^3) with u = log_p(1+p)/p == 1 mod p, and binom(s(x), 2) = f_2(b) + p (2 s(b) - 1)/(2 b) y + O(p^2);
mu restricted to the ball and pulled back by y equals alpha^-2 nu_(oo -> b/p^2) (K-35 Lemma A). Therefore
  c_0 == sum_b alpha^-2 mu0_b,  c_1 == sum_b alpha^-2 (s(b) mu0_b + p b^-1 m1(b)),  c_2 == sum_b alpha^-2 (f_2(b) mu0_b + p ((2 s(b) - 1)/2) b^-1 m1(b))  (mod p^2),
mu0_b = [b/p^2] - alpha^-1 [b/p]. s(b) mod p^2 from log(b^(p-1)) mod p^3, written b = b0 (1 + p v) (b0 = b mod p): log = log(b0^(p-1))
+ (p - 1)(p v - p^2 v^2/2) mod p^3 (p >= 5). QED
Built-in checks (every run): T_2, T_3 Hecke relations, periodicity and plus-symmetry of [.] on 2000 rationals (SELFTEST);
Tab[y][oo] = phi[y] for all y (TABCHECK); for every ball the T_p identity sum_t [(b + t p^2)/p^3] == a_p [b/p^2] - [b/p] mod p,
computed through the coset tables (tpmismatch must be 0).

## 4. Validation (k36/out/k36_validate.log: RESULT PASS; k36/out/k36_vs_ps1_medium.log)
- All 74 primes of K-35's table k35/out/k35_cmp.tsv (p = 5 .. 397): HC (c0, c1, c2 mod p^2) EQUAL to K-35's, tpmismatch 0.
- p = 5 .. 47 (13 primes): brute first moments (direct level-p^3 sums, m1mismatch 0 on every ball) and plain level-p^3
  Riemann sums (no moments at all) give the same c0, c1, c2.
- The referee's independent program (checks/chk_k35_ms.log: own modular symbols, level-p^4 sums) at p = 5 .. 23 (7 primes):
  c2(HC) == -c2(referee) mod p^2 at all 7 (the referee's orientation lambda = -1).
- Reds: table value phi[5] + 1 at p = 5 .. 23: c0, c1 != 0 and tpmismatch > 0 at 7/7.
- Against PS1 (k35/bin/k35_ps1 all, run read-only) at p = 211, 307, 503, 1009: identical (c0, c1, c2) (c2 = 18877, 36456, 102871,
  558517); HC 0.4 s vs PS1 29.6 s at 1009.
Independence: k36_hc.c shares no code with k35 (its own symbol evaluator, class index, alpha iteration, p-adic logarithm,
continued-fraction pieces, and no Gamma0(Np) representatives or equivariance formula). It shares the input table A (whose equality
up to sign with the referee's from-scratch table is REFEREE_K35 Sec. 2) [G3, 18 Dec: and the table is verified by period integrals,
checks/chk_k36_ms.py (REFEREE_K36 Sec. 3): table = +Re<r>/Omega^+ at all 390 classes, max deviation 5.7e-14, gcd 1; red refused] and the definitions (Lemma A, the Taylor step).

## 5. p = 16,231
Run 17 Dec 2026 10:00:04-10:08:51 +04 (k36/runs/hc_16231_all.log, .time): one process, 179 CPU-s, 527 s wall at load ~62,
max RSS 40 MB:   HC 16231 128 0 0 46047347 tpmismatch 0 nballs 263429130 secs 181.4
- c_0 = c_1 = 0 mod p^2 (Thm K35-A(i) predicts it; a first consistency check on 2.6e8 balls).
- c_2 mod p = 0: predicted by Thm K35-A(v) from D(16231) = 0, which comes from K-34's independent height program. A wrong c_2
  would satisfy this with chance about 1/p = 6e-5: a second, non-trivial consistency check.
- c_2 mod p^2 = 16,231 x 2,837 != 0, so v_p(c_2) = 1. If PS1 (k35 kit) gives the same value, Thm K35-A(iii) gives
  Sha(389a1)[16231^oo] = 0 (and then v_p(Reg_gamma) = 1, d(0) a unit, by the referee's remark).
- T_p identity on all 263,429,130 balls: 0 mismatches.

## 6. Normalisation (referee fix F4)
1. [oo -> 0] = 0 (L(E,1) = 0, rank 2; table value phi[N] = 0). N = 389 is prime, so every cusp is Gamma0(N)-equivalent to 0 or oo
   and for every r either (oo -> r) or (0 -> r) is a closed cycle on X_0(389); since int over (oo -> 0) is 0, in both cases
   <r> := 2 pi i int_(i oo)^r f(z) dz is the integral of 2 pi i f dz over an element of H_1(X_0(389), Z), and conversely every element of H_1 is a Z-combination of such paths
   (Manin), so span_Z{<r>} = {int_gamma 2 pi i f dz : gamma in H_1(X_0(389), Z)}.
2. 389a1 is the optimal curve of its class (the class has one curve: no rational isogeny); pi: X_0(389) -> E with pi^* omega_E =
   c 2 pi i f dz, c the Manin constant. pi_*: H_1(X_0(389), Z) -> H_1(E, Z) is onto (J_0(389) -> E has connected kernel), so
   span_Z{<r>} = Lambda_E / c, Lambda_E the Neron period lattice.
3. Delta(389a1) = +389 > 0, so Lambda_E = Z Omega^+ + Z i Omega^- is rectangular, Re(Lambda_E) = Omega^+ Z, and Omega_E = 2 Omega^+.
   f has real coefficients, so <-r> = conj <r> and the plus symbol is Re <r>; span_Z{Re <r>} = (Omega^+/c) Z.
4. The table is the primitive integral plus symbol (values -2..2, gcd 1; the plus f-eigenspace is 1-dimensional), hence
   [r] = +- c Re<r>/Omega^+ exactly. L_p computed here = +- c (Omega_E/Omega^+) L_p(normalised by Omega_E) = +- 2c L_p^Neron, or +- c
   times the Omega^+-normalised one: a unit factor at p = 16,231 provided p does not divide c.
5. p does not divide c (G1, 18 Dec; first-hand): c = 1. Cesnavicius, "The Manin constant in the semistable case", Compositio Math.
   154 (2018) 1889-1920, arXiv:1703.02951, abstract: "We prove the Manin conjecture for semistable E"; 389 is prime, so 389a1 is
   semistable and, being the optimal curve (class of size 1; LMFDB 389.a1: Gamma0-optimal, Manin constant 1), has c = 1.
   Independently, the period integrals of checks/chk_k36_ms.py (REFEREE_K36 Sec. 3) give span_Z{Re<r>} = Omega^+ Z, i.e. c = 1
   given items 1-2. The earlier second-hand Mazur / Agashe-Ribet-Stein step is dropped.
6. Sign (G2, 18 Dec; first-hand): REFEREE_K36 Sec. 3 shows the table equals +Re<r>/Omega^+ for <r> = 2 pi i int_(i oo)^r f dz
   (lambda = +1 at all 390 classes); the K-35 referee's from-scratch symbols carry the opposite orientation (lambda = -1). A global
   sign would not change v_p(c_2) anyway. Kato's divisibility f_E | L_p in Lambda and Thm K35-A use only v_p, so units (sign, 2, c)
   are harmless.
7. The factor 8 eps_p in c_2 == 8 eps_p D(p) mod p (73/73 primes, K-35): plausible source 2^2 (SW's h_p = 2 log, squared in the
   2x2 determinant) x 2 (Omega_E = 2 Omega^+); it is the MTT p-adic BSD formula mod p, CONJECTURAL, and NOT load-bearing here.

## 7. Fixed final step (referee fixes F1-F3): k36/final_16231.zsh
Reads k35/runs/ps1_16231/part_*.log and .bin read-only (does not touch the running kit), runs `k35_ps1 TABLE final 16231 4` into
k36/runs/ps1_final_16231.log, then prints exactly one verdict:
ACCEPT only if c0 = c1 = 0 mod p^2, m0mismatch = 0, c2 == 0 mod p, c2 != 0 mod p^2 AND HC gives the same c0, c1, c2 (then the
acceptance line `PS1 16231 128 0 0 <c2> m0mismatch 0`); FAIL if c0/c1 != 0, m0mismatch > 0, c2 != 0 mod p (contradicts Thm
K35-A(v)), or the programs disagree; UNDECIDED if c2 == 0 mod p^2 (v_p >= 2: mod-p^3 run needed); PENDING otherwise.
`final_16231.zsh selftest` exercises all seven branches on synthetic lines (log in this step: ACCEPT, FAIL x4, UNDECIDED, PENDING).

## 8. How to re-run
- Build + validation (~1 min, < 50 MB): zsh $BSD/k36/k36_validate.zsh -> RESULT PASS
- p = 16,231 one process (~2.5 CPU-min, ~70 MB; ~9 min wall at load 60):
  $BSD/k36/bin/k36_hc $BSD/full/runs/sha389_20261125/sha389_A_table.txt all 16231
- or detached parts: zsh $BSD/k36/kit_hc_16231.zsh start 4, then ... final 4
- Verdict (after the 4 PS1 RESULT lines): zsh $BSD/k36/final_16231.zsh
- Program 1 (PS1) is k35/k35_ps1.c (claim 2026-12-17-k35-...); program 2 (HC) is k36/k36_hc.c (this claim).

## 9. Certification (18 Dec 2026, `date` checked)
- 13:23-13:32 +04: k36/watch_final_16231.zsh ran the unmodified k36/final_16231.zsh after the four PS1 parts finished. PS1 final:
  "PS1 16231 128 0 0 46047347 m0mismatch 0 nballs 263429130 secs 364.1" (k36/runs/ps1_final_16231.log); HC (17 Dec, and the
  referee's own build): "HC 16231 128 0 0 46047347 tpmismatch 0". Verdict line: ACCEPT (Status above).
- Thm K35-A(iii) (refereed, REFEREE_K35): c_2 != 0 mod p^2 => Sha(389a1)(p) = 0. Hypotheses at 16,231: good ordinary, a_p = 128
  != 1 mod p, rho-bar_p surjective, c_v = 1, no torsion, Manin constant 1 (6.5 above).
- Combined statement (prime by prime; with the refereed tally code/b214_tally.py re-run 18 Dec 13:36-13:37 +04, log
  full/runs/b214_20261218/tally.log: "STATEMENT='every prime p <= 54581 except 16231' red=OK VERDICT PASS", certified=6305;
  list full/runs/b214_20261218/certified_primes.txt): Sha(389a1/Q)[p^oo] = 0 for every prime p <= 54,581 and for every
  supersingular prime p < 100,000 (the eleven above 54,581: 58,631, 61,751, 62,801, 65,003, 66,571, 66,851, 75,431, 79,979,
  88,651, 90,227, 94,343), plus 740 further ordinary primes in [54,601, 62,753] (6,306 primes in all). For p = 2 and the good
  ordinary p < 48,859 other than 16,231 this is Stein-Wuthrich 2013 Thm 12.3; every other prime has two programs. Computer-assisted,
  internal referees, not peer reviewed; finiteness of Sha(389a1) is not shown.
- Re-run the verdict: zsh $BSD/k36/final_16231.zsh (reads the PS1 part logs;
  ~6 CPU-min for the PS1 final pass); HC alone: Sec. 8.
