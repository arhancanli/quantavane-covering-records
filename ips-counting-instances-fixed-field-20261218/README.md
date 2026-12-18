# Counting instances over a fixed prime field: short constant-depth IPS refutations, and ELGT's knapsack instance

Released 18 December 2026. Checked by two independent programs and an internal referee (with its own third program);
not peer reviewed. This is an upper-bound note (it shows that certain instances are easy), not a lower bound, and it says
nothing new about AC0[p]-Frege beyond "this instance cannot be used for it". The separation part is observation-level.

## Setting
F_q is a finite field of characteristic p, B_i = x_i^2 - x_i. An IPS_LIN refutation of f is a pair (g, h) of algebraic
circuits with g f + sum_i h_i B_i = 1 as polynomials; sizes are wire counts of constant-depth circuits. A polynomial A is
syntactically Boolean if it is built from variables, 0/1, NOT (1 - a), AND (product), OR (1 - prod(1 - a_k)) and
MOD-indicators 1 - M^{q-1} (the image of AC0[p] formulas under the Grochow-Pitassi translation).

## Results
**Theorem K (counting instances).** Let A_1..A_r be syntactically Boolean, of depth <= D and total size s, and
w_1..w_r in F_q. Let R_0 = {0}, R_k = R_{k-1} union (R_{k-1} + w_k). If beta is not in R_r, then
f = sum_j w_j A_j - beta has a constant-depth IPS_LIN refutation over F_q with g = f^{q-2}, of depth O(D), size
poly(s, r, q) and degree O(q deg A).

**Corollary K0 (linear forms).** For A_j = x_j, R_n is exactly the set of values of sum w_j x_j on {0,1}^n. So every
Boolean-unsatisfiable linear form sum_i alpha_i x_i - beta over F_q has a constant-depth IPS_LIN refutation of size
poly(n, q) and degree O(q).

**Corollary K2 (ELGT's instance over a fixed prime field).** For p >= 5, the knapsack-mod-p instance ks_{w,p} of Elbaz,
Govindasamy, Lu and Tzameret (arXiv 2506.17210, Sec. 3.2; ks^(i) = 1 - ml(L_i^{p-1}) with ml outside the power, r <= 3,
beta in F_p) has a constant-depth IPS_LIN refutation over F_p of size polynomial in the instance size and p. Their
Theorem 24 shows that every constant-depth multilinear IPS_LIN' refutation of the same instance has superpolynomial size
(product depth up to logloglog n / 4). So constant-depth multilinear IPS_LIN' and constant-depth IPS_LIN separate
superpolynomially over the fixed field F_p.

Proof idea. Fermat makes the multiplier free: 1 - f^{q-1} = -prod_{c != beta}(K - c) with K = sum w_j A_j. A one-pass
counter shows that prod_{c in R_k}(K_k - c) = lambda_k prod_{c in R_{k-1}}(K_{k-1} - c) + (A_k^2 - A_k) Q_k(A_k), where
Q_k is a second divided difference (at most q^2 terms). Booleanity A^2 - A of each piece is certified gate by gate; for a
MOD-indicator, E^2 - E = M^{q-2}(M^q - M), and M^q - M is in the Boolean ideal by Frobenius (this step is Theorem 59 /
Lemma 61 of ELGT). For the literal multilinear ks_{w,p}, a transfer certificate for L^{p-1} - ml(L^{p-1}) (term by term,
using ELGT's remark that factors sharing y-variables are equal) moves the refutation from 1 - L^{p-1} to 1 - ml(L^{p-1}).
Since r <= 3, the bound also follows from a constant-size refutation of z_1 + .. + z_r - beta and the substitution
z_j := A_j (the method of Hakoniemi, Limaye and Tzameret, arXiv 2412.20114, Sec. 6.5).

Remarks (same note, internal referee): an evaluation barrier. Every measure that reads a certificate only on a grid
F_q^n (q <= poly(n)), or on any poly-size Galois-stable point set outside the cube, and is at most polynomial in the size
of every tuple, valid or not, cannot prove superpolynomial constant-depth Boolean-ideal-membership or IPS_LIN lower
bounds: a small invalid telescoping tuple agrees there with a valid certificate. This extends the idea of HLT24 Thm 65.

## What is new and what is known
- Known: the multilinear-vs-general separation of constant-depth IPS in positive characteristic over fields of size
  n^{omega(1)}: Behera, Limaye, Ramanathan and Srinivasan (BLRS, arXiv 2506.16397, ICALP 2025), Theorem 1.6 (lower
  bound, field size p^k > 2^{Omega(log^2 n)}) with Theorem 1.8 (poly(s, p) refutations when beta is outside F_{p^k}) and
  Remark 1.10; they credit the observation to Tzameret. We do not claim the first such separation.
- Known: the Frobenius certificates for node field equations (ELGT Thm 59 / Lemma 61); subset-sum upper bounds
  (Forbes, Shpilka, Tzameret and Wigderson, Sec. 4; HLT24 Sec. 6.5; BLRS Thm 1.11).
- New to our reading of these papers (ELGT v1 and BLRS v1, the current arXiv versions on 18 December 2026):
  (1) the separation over a FIXED prime field F_p, p >= 5, on ELGT's own instance with beta in F_p (Corollary K2);
  (2) Corollary K0: size poly(n, q) for every unsatisfiable linear form over F_q. The closest result, BLRS Theorem 1.9,
  gives size (n/kp)^{O(kp)} and degree O(kp) over F_{p^k} (n > kp). For fixed q both are polynomial in n; our exponent
  does not depend on q, so for q = p^k <= poly(n) with kp growing, ours is polynomial where Theorem 1.9 is
  superpolynomial. Their degree O(kp) is smaller than our O(q). The counter is the circuit form of a degree-q
  PC-style derivation, so experts may regard the idea as folklore; we did not find the size statement.

## Files
- `code/factory36.py`, `code/poly.py`: program A. Generates random counting instances (pieces from the VAR/NOT/AND/OR/MOD
  grammar, p = 3, 5, 7) and subset-sum instances, builds the Theorem K refutation for every beta outside the value set,
  and checks g f + sum h B = 1 by exact sparse expansion. Also block streaming (an outline result, not claimed here).
- `code/checker_b.py`: program B, no shared code. Evaluates g f + sum h B at 12 random points of F_{p^k}
  (|F| = 78,125 to 177,147) with its own field arithmetic; re-checks unsatisfiability on the cube; a red (one perturbed
  coefficient) must fail.
- `code/extra36.py`: the Frobenius certificate on 300 random formulas, and the constructive part of the point-set barrier
  over F_9.
- `certs/certs.jsonl.gz` (80 Theorem K refutations, including subset sum at p = 11, n = 8) and `certs/certs_block.jsonl.gz`.
- `logs/factory.log`, `logs/extra36.log`: the original run, with these RESULT lines:
  `RESULT factory D2-IPS36 generated=1146 survivors=27 certs_ok=687 certs_bad=0 invent_killed=380 invent_still=0 invent_bad=0`
  `RESULT checker_b certs=80 ok=80 bad=0 unsat_ok=80 reds_caught=80/80`
  `RESULT lemma36F formulas_ok=300 bad=0 reds_caught=149/149`
- `referee/referee_p35_36.py`, `referee/referee_p35_36_fred.py`, `referee/referee_p35_36.log`: the referee's own program
  (exact algebra over F_p, the counter rebuilt from the text, an independent substitution refutation, and ELGT-shaped
  instances over F_5 in the literal multilinear form). Its RESULT lines:
  `RESULT F frobenius ok=240 bad=0 reds_caught=89/142`
  `RESULT G grid div_ok=4 grid_vanish_ok=4 red_caught=3 red_missed=1 tel_ok=4`
  `RESULT E elgt_type Dcert_ok=8 Kprime_ok=4 N_struct_eq_ml=8 Sprime_ok=4 flit_multilinear=4 lit_ok=4 lit_red_caught=4 max_terms_h=13808`
  `RESULT KS K_ok=504 K_red_caught=504 S_ok=504 bool_ok=300 sat_red_ok=789 unsat_but_beta_in_formal_R=207`

## How to re-run
Python 3 (numpy for program B). From this folder:
```sh
gunzip -k certs/certs.jsonl.gz certs/certs_block.jsonl.gz
cd code
python3 -I checker_b.py ../certs/certs.jsonl 12          # program B on the stored refutations (about a minute)
python3 -I checker_b.py ../certs/certs_block.jsonl 12
mkdir -p ../out && P1_SECONDS=420 P3_MAX=1500 python3 -I factory36.py ../out 36   # program A (about 13 min)
python3 -I extra36.py ../out/extra36.log                 # about 20 s
cd ../referee
python3 -I referee_p35_36.py rerun.log                   # referee program, about 35 s, seed 20261218
python3 -I referee_p35_36_fred.py                        # red-vacuity add-on
```

## References
Elbaz, Govindasamy, Lu, Tzameret, Lower Bounds against the Ideal Proof System in Finite Fields, arXiv 2506.17210.
Behera, Limaye, Ramanathan, Srinivasan, New Bounds for the Ideal Proof System in Positive Characteristic, arXiv 2506.16397
(ICALP 2025). Hakoniemi, Limaye, Tzameret, arXiv 2412.20114. Forbes, Shpilka, Tzameret, Wigderson, Proof complexity lower
bounds from algebraic circuit complexity, Theory of Computing 2021 (arXiv 1606.05050). Govindasamy, Hakoniemi, Tzameret,
FOCS 2022 (arXiv 2205.07175). Grochow and Pitassi, J. ACM 2018.

AI assistance: the constructions, the programs and the first write-up were produced with AI assistance and checked by
independently written programs and an internal referee; the author is responsible for every statement.
