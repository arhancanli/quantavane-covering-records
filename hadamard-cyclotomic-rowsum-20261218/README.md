# Hadamard matrices of order 4p: a row-sum bound for cyclotomic Goethals-Seidel quadruples, and 26 checked matrices

Released 18 December 2026. Checked by two independent programs and an internal referee; not peer reviewed. Lemma RS is an elementary consequence of the standard necessary
conditions of the orbit method (Djokovic; Djokovic-Kotsireas); we present it as an observation, not as a new theorem.

## Setting
A Goethals-Seidel (GS) quadruple of length p is four +-1 sequences on Z_p whose periodic autocorrelations sum to 0 at every
nonzero shift; it gives a Hadamard matrix of order 4p. Let H be a subgroup of F_p^* of order f and index e (p - 1 = ef). A
sequence is H-cyclotomic if it is constant on {0} (value s_i0) and on each coset of H (values s_ij).

## Results
**Lemma RS.** If four H-cyclotomic sequences form a GS quadruple, then f <= e + 1, i.e. p <= e^2 + e + 1. If f = e + 1 and
e >= 3, then R = sum_i r_i^2 = 4 and sum_i s_i0 r_i = -2, where r_i = sum_j s_ij.
Proof. Applying the GS identity to the all-ones vector gives sum_i x_i^2 = 4p with row sums x_i = s_i0 + f r_i. Expanding,
f R + 2 sum_i s_i0 r_i = 4e. Each r_i = e mod 2 and R = 0 is impossible, so R >= 4; |sum s_i0 r_i| <= R gives f <= 4e/R + 2 <= e + 2,
and f = e + 2 would make p = (e+1)^2 composite. If f = e + 1 then (e - 1) R <= 4e, so R < 8 for e >= 3, which forces R = 4.

**Consequences.** (RS1) A cyclotomic template of fixed index e covers at most the primes p <= e^2 + e + 1: no fixed template
reaches infinitely many primes, and the row sums already fail before any Gauss-sum condition is reached. (RS2) For a safe
prime p = 2r + 1 (r >= 5 prime; e.g. p = 863) the only nontrivial multiplicative symmetry of a GS quadruple is H = {+1, -1}.
(RS-G) If every row sum is within sigma of fZ and f > 2 sqrt(p) + sigma, then sigma >= sqrt(p). (RS3) Legendre-type sequences with
at most k changed entries per sequence need k >= (sqrt(p) - 1)/2 for p >= 41.

**26 matrices.** An exhaustive meet-in-the-middle search over every template with 2 <= e <= 12 and every prime 5 <= p <= 400 found
GS quadruples for 26 (p, e) pairs, covering p = 5, 7, 11, 13, 17, 19, 23, 31, 37, 41, 43, 61, 73, 157 (`run/survivors.jsonl`). Each
was rebuilt by a second program, which forms the 4p x 4p Goethals-Seidel array and checks H H^T = 4p I exactly; flipping one
entry breaks all 26. The bound f = e + 1 is attained at (p, e) = (7, 2), (13, 3), (43, 6), (73, 8), (157, 12), all with R = 4 and
sum s_i0 r_i = -2. These orders are all known; the matrices are checked examples of the extremal case, not new orders.

**Reduction (conditional).** Define C-MULT (OPEN): for odd a, b, H(4a) and H(4b) imply H(4ab). Then the Hadamard conjecture
is equivalent to C-MULT together with H(4p) for every prime p = 3 mod 4 (Sylvester doubling; Miyamoto, J. Combin. Theory
Ser. A 57 (1991): H(q - 1) implies H(4q) for prime powers q = 1 mod 4). The reduction is only as strong as C-MULT.

## Prior work
D. Z. Djokovic and I. S. Kotsireas on GS difference families and the orbit method (e.g. arXiv:1802.00556, arXiv:1301.3671);
Goethals-Seidel (1967); Miyamoto (1991). The explicit bound |H| <= e + 1 was not found stated in the work we searched.

## How to re-run
Python 3 with numpy. From this folder:
```sh
python3 -I code/factory.py 400 12 run2                 # program 1: exhaustive search (writes run2/survivors.jsonl; compare run/factory.log)
python3 -I code/verify2.py run/survivors.jsonl 1000    # program 2: H H^T = 4p I for every witness, red flip fails
cd referee && python3 -I ref_abel.py ../run/survivors.jsonl   # the referee's own check (compare ref_abel.log)
```

## Left out
Larger searched witnesses not yet re-checked by the referee (p = 211 and above), exploratory searches, and the internal
referee report. Nothing in the programs was edited.

AI assistance: the searches, the programs and the first write-up were produced with AI assistance and checked by
independently written programs and an internal referee; the author is responsible for every statement.
