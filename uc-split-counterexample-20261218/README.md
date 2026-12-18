# Union-closed sets: a 9-point family that breaks the split induction for an entropy form of Frankl's conjecture

Released 18 December 2026. Checked by two independent programs and an internal referee; not peer reviewed.

## Setting
F is a union-closed family on a ground set U with m = |F| >= 2 members; A is a uniformly random member; p_y = P(y in A).
f(S) = H(A n S) (Shannon entropy in nats). For a set function f with f(empty) = 0 the Lovasz extension at a vector q is
f^L(q) = integral_0^1 f({y : q_y >= theta}) d theta. Put I(F) = f^L(p) and W(F) = 2 I(F) - ln m.
The statement "W(F) >= 0 for every union-closed F" (call it OW) implies Frankl's conjecture (some element lies in at least
half of the sets), because I(F) <= p_max ln m. OW is OPEN; nothing here proves or refutes it.
For a point x with 0 < p_x < 1: F1 = {S - x : x in S in F}, F0 = {S in F : x not in S}, both union-closed.
SPLIT-point (a natural inductive route to OW): every F has a point x with W(F) >= p_x W(F1) + (1 - p_x) W(F0).

## Results
**Theorem 1 (SPLIT-point is false).** Let X = {x1, x2, x3}, U = X u {0, ..., 5} and
F = { empty, {x1}, {x1, x2}, X, X u ({0..5} - i) for i = 0..5, X u {0..5} }  (n = 9 points, m = 11 members).
F is union-closed, W(F) = 0.704526929102 > 0, and at every one of the 9 points the SPLIT margin
W(F) - p W(F1) - (1-p) W(F0) is negative; the largest is -0.0056061228408. (Without the member X the family has m = 10 and
SPLIT holds, margin +0.0816; X is essential.) Since SPLIT-point holds for every family on at most 5 points (exhaustive, an earlier internal run), the
least failing ground-set size is between 6 and 9.

**Cones.** C(k) = {empty, {x}} u { {x} u S : S in [k], |S| >= k-1 } (n = k+1, m = M = k+3). With h the binary entropy:
M SPLIT(x) = 4 h(1/M) + (k-3) ln M - (k-2) ln(k+2), M SPLIT(y) = 4 h(1/M) + (k-3) ln M - (k-2) ln k - ln 3 + (4/3) ln 2.
SPLIT(x) < 0 for every k >= 5 (exact values for k = 5..14; for k >= 10 from h(1/M) <= (ln M + 1)/M). SPLIT(y) > 0 for k <= 18 and
< 0 at k = 19 (-0.0015259019703), 20, 30, and for all large k (M SPLIT(y) = 3 - ln k - 0.1744 + O(ln k / k)). So the cones
C(k) are further counterexamples at k = 19, 20, 30 (checked) and for all large k.

**Lemma 1 (the split identity, any family).** With q1, q0 the frequency vectors of F1, F0 on U - x, q = p q1 + (1-p) q0 and
g(S) = I(1[x in A]; A n S):
W(F) - p W(F1) - (1-p) W(F0) = 2 [ (p - 1/2) h(p) + p (f1^L(q) - f1^L(q1)) + (1-p) (f0^L(q) - f0^L(q0)) + int_p^1 g(U'_theta(q)) d theta ].
Proof: f(S) = p f1(S) + (1-p) f0(S) + g(S) and f(S + x) = h(p) + p f1(S) + (1-p) f0(S) for S in U - x; integrate over theta
and use ln m = h(p) + p ln m1 + (1-p) ln m0. On a cone (F0 = {empty}) the margin is exactly 2[(p - 1/2) h(p) - p(1-p) I(F1)]:
the gain at the split point is about half the loss, which is why cones break the induction.

**Lemma 2 (the deletion identity, any family).** For F' = F restricted to U - x, with N = m - |F'| doubled pairs and the law
nu of A - x on F': W(F) - W(F') = 2 [g_nu^L(p) - g_u^L(p')] + 2 int_0^(p_x) H(1[x in A] | A n U'_theta(p)) d theta - ln(m/m').
A sufficient condition LB(x) >= 0 for "deleting x does not raise W" follows by concavity and convexity; it fails on 6,256 of
34,387 small families while deletion itself holds on all of them, which locates the lost term (the information the frequent
coordinates carry about whether a member is doubled).

**Trace form.** TOW: int_0^1 ln |F restricted to U_theta(p)| d theta >= (1/2) ln m. Proved: OW implies TOW implies Frankl's 1/2;
TOW is additive over products (equality on power sets); deleting a point with no doubled pairs does not lower the left side;
the interpolations f^L(p^r p_max^(1-r)), 0 <= r <= 1, give a monotone family of statements between OW (r = 1) and
Frankl (r = 0). TOW is OPEN.

## Prior work
Gilmer (2022) introduced the entropy method; Alweiss-Huang-Sellke, Chase-Lovett, Sawin, Cambie and Yu developed it, and the
constant now stands a little above (3 - sqrt5)/2 = 0.38196... We did not find the Lovasz-extension form OW, the
split-point induction or TOW in that literature.

## How to re-run
Python 3 with numpy and mpmath. From this folder:
```sh
cd code
python3 -I splitcex2.py 5 15 16 17 18 19 20 30   # program 2 (mpmath, 60 digits): cones C(k) and D(6,3), closed forms
python3 -I splitscan2.py                         # program 2: the D(k,c) scan (first failure n = 9)
python3 -I suffdl.py                             # Lemma 2 test on all small families; also checks D(6,3) with program 1 (fac47.py)
cd ../referee && python3 -I ref_uc.py            # the referee's own program (compare ref_uc.log)
```

## Left out
The factory of 7,656 candidate statements and its survivor lists (one program; candidates, not results), and the internal
referee report. Nothing in the programs was edited.

AI assistance: the searches, the programs and the first write-up were produced with AI assistance and checked by
independently written programs and an internal referee; the author is responsible for every statement.
