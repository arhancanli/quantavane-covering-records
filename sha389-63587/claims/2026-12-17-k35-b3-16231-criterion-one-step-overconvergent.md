# K-35 (D1, LEFT B3): the exact criterion at p = 16,231 and a one-step overconvergent program (PS1) for c_2 mod p^2 (17 Dec 2026)

CERTIFIED 18 Dec 2026 13:32 +04: with HC (K-36) the kit decided p = 16,231: ACCEPT, c_2 = 16231 * 2837 mod p^2, so
Sha(389a1)[16231^oo] = 0 by Thm K35-A(iii). See claims/2026-12-17-k36-b3-16231-second-program-hecke-coset.md Status and Sec. 9.

Status: PENDING fresh referee. Tiers, plainly:
- Sec. 2 (Theorem K35-A): a corollary of published theorems (Schneider/Perrin-Riou, Kato, Cassels), read first-hand in the
  Stein-Wuthrich 2007 draft; the sharpening (iii)-(iv) (parity + integrality, NO regulator input for the mod-p^2 test) is ours, proof here.
- Sec. 3 (Lemmas A-D, the PS1 method): elementary, full proofs here. Novelty: method-level (a one-U_p-step Pollack-Stevens
  computation of first moments mod p on Gamma0(Np), used to replace level-p^3 Riemann sums). Not a new theorem about Sha.
- Sec. 4: Tier-5 computations, three programs (two algorithms), reds. NOTHING new about Sha(389a1)[16231] is proved yet:
  the p = 16,231 run is a hand-back kit (Sec. 5).

E = 389a1: y^2 + y = x^3 + x^2 - 2x, N = 389, rank 2, E(Q) = Z P1 + Z P2 (P1 = (-1,1), P2 = (0,0)), no torsion, c_389 = 1.
p = 16,231: a_p = 128 (good ordinary, a_p != 0, 1 mod p), #E(F_p) = 16,104 (prime to p), D(16231) = 0 (K-34 program A).

## 0. Intuition
L_p(E,T) = sum c_j T^j. Rank 2 forces c_0 = c_1 = 0; the p-adic BSD shape says c_2 = eps_p Reg_gamma #Sha (units here).
Reg_gamma is a p-adic integer whose reduction mod p is K-34's D(p). At a "regulator-Wieferich" prime (D(p) = 0) the leading
coefficient c_2 is divisible by p whatever Sha is, so the mod-p certificate is blind there by necessity, not by bad luck.
One more p-adic digit decides: Cassels makes #Sha(p) a square, so v_p(#Sha(p)) <= 1 already forces Sha(p) = 0, and Kato's
divisibility gives v_p(#Sha(p)) <= v_p(c_2) - v_p(Reg_gamma) <= v_p(c_2). So c_2 != 0 mod p^2 suffices with NO regulator data.
Extremal case: v_p(Reg_gamma) = 1 and Sha(p) = 0 gives v_p(c_2) = 1 exactly (IMC), the expected situation at 16,231.
What does the work: Kato's integral divisibility (rho-bar surjective, semistable) and integrality of Reg_gamma; the square.
Units: c_j in Z_p with L_p normalised by the Neron period (Manin constant prime to p), gamma = 1 + p.
Computation: c_2 mod p^2 needs the first moments mod p of the MTT measure on the p^2 balls b + p^2 Z_p. Riemann sums get them
from level p^3 (about p^3/2 = 2.1e12 symbols at 16,231; the running certR16231 kit). One U_p step of Pollack-Stevens on
Gamma0(Np) gets them from (N+1)(p+1) = 6.33e6 table entries, each a sum of p symbols, then Gamma0(Np)-equivariance carries
them to every ball. The first moment is all that is needed because only ONE extra digit is needed.
Toolbox: MTT measure, U_p eigen-property of the p-stabilisation, Manin continued fractions, Gamma0(Np)-equivariance of the
distribution-valued symbol, Taylor expansion of binom(s(x), j) on balls, Kato, Schneider/Perrin-Riou, Cassels-Tate.

## 1. First-hand sources (this step)
- Stein-Wuthrich 2007 draft (SSD quantavane-archive/bsd/lit/sw07/sw.txt): eq. (6) l. 430-441 (h_p = 2 log_p(sigma_p(t)/e),
  sigma_p in Z_p[[t]]); P_n and L_alpha = lim(alpha^-k P_k - alpha^-(k+1) P_(k-1)) l. 255-282 (the MTT measure);
  eps_p = (1 - 1/alpha)^2 l. 283-286; Reg_gamma = Reg_p / log_p(kappa(gamma))^r l. 518-526; Thm 3 l. 603-612; Kato's Thm 5
  l. 679-685 (semistable: all odd p); Algorithm 11 and its proof l. 880-925 (b_p = ord L_p^* - ord eps_p - sum ord c_v - ord Reg_gamma).
- Pollack-Stevens, Ann. Sci. ENS 44 (2011) 1-42: bibliographic page and abstract read (numdam); PDF stored at
  k35/lit/pollack_stevens_asens2011.pdf but NOT read (no text extractor on this machine). Sec. 3 below does not rely on it:
  every lemma used is proved here from the MTT distribution relation.
- Mazur-Tate-Teitelbaum (1986): NOT read; the measure is taken from the SW formula above.

## 2. Theorem K35-A (exact criterion at an ordinary p; stated for p = 16,231)
Hypotheses (all hold at p = 16,231): p odd, good ordinary, a_p != 1 mod p, rho-bar_p surjective (389a1 semistable, no p-isogeny),
Manin constant prime to p (semistable: Mazur), c_v = 1, E(Q)_tors = 0, r = rank E(Q) = 2.
(i) c_0 = c_1 = 0.
(ii) If c_2 != 0 then Sha(E/Q)(p) is finite, Reg_p != 0, and v_p(#Sha(p)) <= v_p(c_2) - v_p(Reg_gamma).
(iii) c_2 != 0 mod p^2  =>  Sha(E/Q)(p) = 0.  (No regulator input.)
(iv) v_p(Reg_gamma) >= 1 (true at 16,231: D = 0) and c_2 != 0 mod p^3  =>  Sha(p) = 0. In general Sha(p) = 0 if
     v_p(c_2) <= v_p(Reg_gamma) + 1; with the IMC (d a unit, Skinner-Urban for 389a1 at good ordinary p >= 3) "iff".
(v) c_2 == 0 mod p always holds when D(p) = 0 (so a level-p^2 certificate cannot exist at 16,231).
Proof. f_E = characteristic series of X(E/Q_oo), Lambda = Z_p[[T]].
 - Integrality of Reg_gamma: for P in E(Q), m = #E(F_p) is prime to p and mP lies in the formal group, mP = (A/e^2, B/e^3) with
   p | e and A, B p-units; t = -x/y, so t/e = -A/B is a p-unit and sigma_p(t)/t in 1 + t Z_p[[t]] (SW l. 438), hence
   h_p(mP) = 2 log_p((t/e)(sigma_p(t)/t)) in p Z_p and h_p(P) = h_p(mP)/m^2 in p Z_p. The pairing (half-differences, p odd) is
   p Z_p-valued, so v_p(Reg_p) >= 2 and Reg_gamma = Reg_p / log_p(1+p)^2 lies in Z_p (v_p(log_p(1+p)) = 1).
 - (i) SW Thm 3: ord_T f_E >= 2. Kato Thm 5: L_p = f_E d, d in Lambda. So T^2 | L_p.
 - (ii) c_2 != 0 gives ord_T L_p = 2, so ord_T f_E <= 2, hence = 2: by Thm 3 Reg_p != 0 and Sha(p) is finite, and
   v_p(f_E^*(0)) = v_p(eps_p) + v_p(#Sha(p)) + v_p(Reg_gamma) (c_v = 1, no torsion). eps_p = (1 - 1/alpha)^2 is a unit since
   alpha == a_p != 1 mod p. c_2 = f_E^*(0) d(0) with d(0) in Z_p, so v_p(c_2) >= v_p(#Sha(p)) + v_p(Reg_gamma).
 - (iii) v_p(c_2) <= 1 and v_p(Reg_gamma) >= 0 give v_p(#Sha(p)) <= 1; Sha(p) finite carries the alternating Cassels-Tate pairing,
   so #Sha(p) is a square: v_p = 0.  (iv) Same with v_p(Reg_gamma) >= 1 and v_p(c_2) <= 2.
 - (v) If c_2 = 0 there is nothing to show. Else by (ii) v_p(c_2) >= v_p(Reg_gamma) >= 1, since Reg_gamma == unit * D(p) mod p
   (K-34 Sec. 3: D is the determinant of h/p, and log_p(1+p)/p == 1 mod p). QED
Answers to the brief: yes, the T^2 coefficient has positive valuation at 16,231 (forced). Finiteness of Sha[p^oo] follows from
c_2 != 0 at ANY precision; Sha[p] = 0 needs v_p(c_2) <= v_p(Reg_gamma) + 1. The deciding computation is c_2 mod p^2 (nonzero =>
Sha(p) = 0 outright); if c_2 == 0 mod p^2, c_2 mod p^3 decides (using D = 0). Reg_p mod p^3 is needed only for the IMC converse.

## 3. The PS1 method (proofs)
Notation: [r] = x+({oo -> r}) the plus symbol of E (integral, table D = 1), period 1, [oo] = 0; phi(x -> y) = [y] - [x].
alpha = unit root of X^2 - a_p X + p. phi_alpha(x -> y) = phi(x -> y) - alpha^-1 phi(px -> py). gamma_{t,k} r = (r + t)/p^k.
For a path pi define nu_pi(t + p^k Z_p) = alpha^-k phi_alpha(gamma_{t,k} pi).
Lemma A. nu_pi is a Z_p-valued measure on Z_p, and nu_(oo -> 0) = mu, the MTT measure mu(a + p^n) = alpha^-n [a/p^n] - alpha^-(n+1) [a/p^(n-1)].
 Proof. Put U psi(x -> y) = sum_{d<p} psi((x+d)/p -> (y+d)/p) and V psi(x -> y) = psi(px -> py). The Hecke relation
 T_p phi = U phi + V phi = a_p phi and U V phi = p phi (translation invariance) give U phi_alpha = (a_p - p/alpha) phi - V phi
 = alpha phi_alpha. Additivity: sum_d nu_pi(t + p^k d + p^(k+1)) = alpha^-(k+1) (U phi_alpha)(gamma_{t,k} pi) = nu_pi(t + p^k).
 Integrality: alpha is a unit. For pi = (oo -> 0): phi_alpha(oo -> t/p^k) = [t/p^k] - alpha^-1 [t/p^(k-1)]. QED
Lemma B (equivariance). For g = (A B; C D) in Gamma0(Np): nu_{g pi} = (x -> (A x - B)/(D - C x))_* nu_pi. Hence
 m0(g pi) = m0(pi) and m1(g pi) == A^2 m1(pi) - A B m0(pi) (mod p), where m_j(pi) = int x^j dnu_pi.
 Proof. (1 t; 0 p^k) g = g' (1 t'; 0 p^k) with t' = (B + tD)/(A + tC) mod p^k (A + tC a unit) and g' in Gamma0(Np) (det 1,
 lower-left p^k C). phi_alpha is Gamma0(Np)-invariant, so nu_{g pi}(t + p^k) = nu_pi(t' + p^k). Mod p: C == 0 and 1/D == A,
 and the moments of nu_pi are integral. QED
Lemma C (one U_p step). m1(pi) == alpha^-1 sum_{t=1}^{p-1} t ([(y+t)/p] - [(x+t)/p]) (mod p) for pi = (x -> y).
 Proof. m1 = sum_t (t nu(t + p) + p int x dnu_{gamma_{t,1} pi}/alpha) == sum_t t alpha^-1 phi_alpha(gamma_{t,1} pi); the
 V-part is alpha^-2 phi(x -> y) sum_t t == 0 mod p. QED
Lemma D (Taylor). With s(x) = log_p x / log_p(1+p), f_0 = 1, f_1 = s, f_2 = binom(s, 2), u = log_p(1+p)/p == 1 mod p:
 c_j == alpha^-2 sum_{b in (Z/p^2)^x} [ f_j(s(b)) phi_alpha(oo -> b/p^2) + p f_j'(s(b)) b^-1 m1(oo -> b/p^2) ]  (mod p^2).
 Proof. mu restricted to b + p^2 Z_p is the push-forward of alpha^-2 nu_(oo -> b/p^2) by x -> b + p^2 x (Lemma A). On that ball
 s(b + p^2 x) = s(b) + p x/(b u) + O(p^3)/p, so f_j(b + p^2 x) = f_j(b) + p f_j'(s(b)) x/(b u) + O(p^2) (j <= 2 < p). QED
Algorithm PS1: (1) table over P^1(Z/Np) (CRT: P^1(Z/N) x P^1(Z/p)): representative R_c, m0(c) = phi_alpha(R_c(0 -> oo)) mod p,
m1(c) by Lemma C (p - 1 symbols); (2) for each b, the Manin continued fraction of b/p^2 writes (oo -> b/p^2) = sum_j M_j (0 -> oo),
M_j = g_j R_c, and Lemma B gives m1 mod p; (3) Lemma D. Built-in checks: sum_j m0 == phi_alpha(oo -> b/p^2) mod p for every b
("m0mismatch" = 0), and c_0 == c_1 == 0 mod p^2 (Thm K35-A(i)); c_1 mod p^2 is a non-trivial test of the m1 table.

## 4. Results (17 Dec, out/k35_run.log, out/k35_cmp.tsv)
Three programs: R = k35_R.py (Python, level-p^3 Riemann sum, Lemma R3 of the lane: about p^3 symbols); O = k35_O.py (Python,
PS1, coset reps from CRT + egcd for every class); PS1 = k35_ps1.c (C, PS1, reps [[1,0],[u,1]] for every class (u:1)).
Shared input only: the level-389 table (certified 25 Nov) and [r] by continued fractions.
- 74 ordinary primes 5 <= p <= 397: PS1 gives c_0 == c_1 == 0 mod p^2 at all 74 and m0mismatch = 0 at all 74 (Thm K35-A(i) and
  Lemma B as live checks). R = PS1 in (a_p, c_0, c_1, c_2 mod p^2) at all 26 ordinary p <= 109; O = PS1 at all 12 ordinary p <= 43.
  "failures: 0", "RESULT PASS". Examples: c_2 mod p^2 = 23 (p=5), 17 (7), 84 (11), 162 (13), 5985 (101).
- Red (m1 table set to 0, i.e. plain level-p^2 data): c_1 mod p^2 changes at 73/74 primes, c_2 at 72/74. So the m1 table
  carries the extra digit and the c_1 == 0 check detects a wrong table.
- p-adic BSD shape mod p (L-side from this step's code vs K-34's independent regulator code, out/regA.tsv): c_2 ==
  8 (1 - 1/alpha)^2 D(p) mod p at 73/73 primes with D(p) != 0 (the constant 8 is the height normalisation of D; no other power
  of 2 fits more than 2). At 16,231, D = 0 predicts c_2 == 0 mod p, as Thm K35-A(v) proves.
- Kit pipeline (part + final) = in-memory run at p = 101 (K = 3): identical line.
- Cost at p = 16,231 (measured): 1.57 ms per table entry at the start, 1.58 ms mid-range, 3.3 ms in the last 1/2000 (the
  N + p + 1 special classes); 6,330,480 entries, about 3.0 CPU-hours in all, 2 MB resident per part. The final pass is
  2.6e8 balls (estimated 5-10 min, 30 MB). Level-p^3 Riemann sums need about 2.1e12 symbols (certR16231), roughly 20x more symbols.

## 5. Hand-back kit for p = 16,231 (NOT run here; detached runs are the coordinator's)
`zsh $BSD/k35/kit_16231.zsh start 8` (8 detached single-thread parts,
~25 min each on a free core, ~2 MB each; load gate < 60), then after 8 RESULT lines in k35/runs/ps1_16231/part_*.log:
`zsh $BSD/k35/kit_16231.zsh final 8` (~10 min, ~30 MB). It prints the PS1 line
and the verdict: FAIL if c_0 or c_1 != 0 mod p^2 or m0mismatch > 0; DECIDES (Sha(389a1)[16231^oo] = 0 by Thm K35-A(iii)) if
c_2 != 0 mod p^2; otherwise the mod-p^3 fallback. Cross-check: c_2 mod p^2 must equal certR16231's value (H3/G3) when it ends.

## 6. Honest gap and next
- Nothing about Sha(389a1)[16231] is proved in this claim; the decision is one run away (two independent routes: PS1 kit here,
  level-p^3 H3/G3 in runs/b214_20261216/certR16231, untouched).
- Next: (1) run the PS1 kit and compare c_2 mod p^2 with certR16231's; (2) heights mod p^3 (sigma_p's t^3 term needs E_2 mod p)
  for v_p(Reg_gamma) by our own code, which with the IMC predicts v_p(c_2) exactly; (3) PS1 with two moments mod p^2 gives c_2
  mod p^3 at the same cost (Thm K35-A(iv) fallback if c_2 == 0 mod p^2).

## 6a. Re-run (from $BSD/k35)
`~/quantavane-engine/.venv/bin/python -I k35_run.py` (compiles bin/k35_ps1, runs R, O, PS1, reds, kappa check, timing; minutes,
< 100 MB) then `tail out/k35_run.log`. Single primes: `python -I k35_R.py 5,7`, `python -I k35_O.py 5,7 [red]`,
`bin/k35_ps1 <table> all 13 [red]`. Table: full/runs/sha389_20261125/sha389_A_table.txt (certified 25 Nov).

## 7. Self-referee (points a fresh referee should press)
- Normalisation: Thm K35-A is about L_p normalised by the Neron period. The table (PARI msfromell, D = 1) is the one used by the
  refereed 25 Nov certificates (claims/2026-11-25-sha389-certificate.md), whose normalisation argument is inherited, not redone
  here. Consistency evidence: the single constant 8 in c_2 == 8 eps_p D(p) mod p at 73/73 primes (a table off by a factor with
  p in its numerator or denominator would break this at that p).
- Lemma C needs only one U_p step because only m1 mod p is used; m2 enters c_2 at p^4/p^2 = p^2 (Lemma D), so it is not needed.
- The C program and Python O share no code (different coset representatives, different CF loops); R shares only [r].
- Thm K35-A(iii) uses Cassels' square for the FINITE Sha(p) (finiteness itself coming from (ii)).
