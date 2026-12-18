# Kakeya sets inside SL2(R): lines lying in the quadric x1 x2 - x3 x4 = 1 of R^4 give dimension 3

Released 19 December 2026. Hand proofs, two separately written programs for the finite checks, and an internal referee
who re-proved every step and wrote a third program. Not peer reviewed. Not formalised in Lean.

Novelty: we found no prior statement of these results. A specialist may know the main theorem as folklore; we have asked
experts and will update this page with what they say.

## The setting
Z = SL2(R) = {g : det g = 1} is a quadric 3-fold in R^4 (the 2x2 real matrices). Its lines are the cosets g(I + tN) with
N of rank one, N = u w^T. Every line of Z is

    l(u, w, alpha) = {g in SL2(R) : g w^perp = alpha u},   alpha != 0,   direction u w^T,

and the directions form the 2-dimensional cone of rank-one matrices, i.e. P^1 x P^1. A Kakeya set of Z is a subset of Z that
contains a unit segment of a line of Z in every direction (or in a positive-measure set of directions). The trivial upper bound
for its dimension is 3.

## Statements

**Proposition 1 (meeting criterion).** For u = (1, x), w = (1, y) (and in general with [a, b] = a1 b2 - a2 b1): two lines
l(u, w, alpha), l(u', w', alpha') with distinct directions meet iff alpha alpha' [u, u'] = [w, w']. In the chart this reads
alpha alpha' (x' - x) = y' - y: "slope equals product of labels". Through a point of Z passes only a one-parameter, curved cone
of lines.

**Lemma I (symplectic incidence bound).** Let S be a (delta, 2)-set of points in a compact affine chart of P^3
(|S cap B(s, r)| <= C (r/delta)^2) with |S| <= C delta^-2, and omega the standard symplectic form on R^4. Then

    #{(s, s') in S^2 : |omega(s, s')| <= delta} <= C delta^-3 log^2(1/delta).

Proof idea: a Fourier majorant turns the count into an oscillatory sum; in a symplectic chart centred at a RANDOM point c the
sum becomes a large-sieve bound controlled by the collision energy of the projection from c; averaging over c, a (delta, 2)-set
has no bad projection centre on average (two points collide only if c is near a 2-plane, a codimension-2 event).

**Theorem Q (L^2 bound for tubes along lines of Z).** Let T be a family of delta-tubes of length 1 in a fixed ball of R^4, each
along a line of Z, with directions in a compact set, |alpha| in a compact subset of (0, oo), and at most m tubes per
delta-cell of directions. Then

    || Sum_T 1_T ||_2^2 <= C ( Sum_T |T| + m^2 delta log^3(1/delta) ).

So if the tubes use at least sigma delta^-2 direction cells and Y(T) in T has |Y(T)| >= lambda |T|, then
|U Y(T)| >= c lambda^2 sigma^2 delta / log^3(1/delta), i.e. the union fills the delta-neighbourhood of Z up to log^3.
This is the Cordoba-form bound for 0/1 tube families. We do NOT claim the weighted (Kakeya maximal function) form; the
standard dyadic pigeonholing of weights would cost one more log and is not written.
At least one log is necessary: lines l(x, y, 1/t(x)) project under pi(g) = (g11, g21) onto the planar lines q = x p - t(x)
(det g = alpha (x g11 - g21) = 1), pi is a submersion on Z, and lifting a Keich/Besicovitch planar family gives one tube per
direction cell with union of measure <= C delta / log(1/delta).

**Corollary Q-dim.** A bounded K in Z containing a unit segment of a line of Z in every direction of a set of directions of
positive measure has Hausdorff dimension 3 and lower Minkowski dimension 3 (Bourgain's discretisation plus Theorem Q).

**Proposition N (null Kakeya sets exist; the referee's construction).** There is a compact Kakeya set of Z of zero
3-dimensional measure: lift a planar Besicovitch set B through pi, K0 = Z cap pi^-1(B) cap (closed ball). So "dimension 3" is
the right statement, not "positive measure".

**Theorem Qq (finite fields, every q).** A Kakeya set K in SL2(F_q) (one line of SL2(F_q) in each of the (q+1)^2 null
directions) has

    |K| >= C(q+3, 4) - C(q+1, 4) = q(q+1)(2q+1)/6   (about |SL2(F_q)|/3).

Proof: Dvir's polynomial method modulo the ideal (det - 1). The top form of a minimal vanishing polynomial vanishes on the
rank-one cone, so det divides it, and subtracting (det - 1) times the quotient lowers the degree.

**Exact minima.** q = 2: min |K| = 6 (bound 5). This is forced: each direction carries q - 1 = 1 line, so K is all of SL2(F_2).
q = 3: min |K| = 19 of 24 points (bound 14), exhaustive over all 2^16 = 65,536 choices; three programs agree.
q = 5: 55 <= min <= 72; q = 7: 140 <= min <= 183 (upper bounds from local search; exact values open).

**Corollary QS (quadric-foliated Kakeya sets in R^4).** For a form q0 of signature (2, 2), a linear form l with
l^T q0^-1 l > 0 and a compact interval I0 of s with 1 + s l^T q0^-1 l > 0, the quadrics Z_s = {q0 + s l^2 = 1} are linear
images of Z. A set E containing, for every s in A in I0, a Kakeya set of Z_s has dim_H E >= 3 + dim_H A; with A = I0,
dim_H E = 4. By Proposition N the class contains Lebesgue-null sets, so it is not vacuous. This is a Kakeya theorem for a
restricted line family in R^4 (each direction's segment is confined to one leaf); it does not touch the general R^4 Kakeya
bound.

## Relation to earlier work
- Katz-Wu-Zahl (arXiv:2211.05194) and Fassler-Orponen prove that "SL2 Kakeya sets" in R^3 have dimension 3. Those are the lines
  (a, b, 0) + span(c, d, 1) of R^3 with ad - bc = 1: lines INDEXED by SL2, not lines lying in SL2(R). Under the Klein-Lie
  correspondence their sets are unions of a 2-parameter family of Legendrian lines of P^3 taken as point sets; ours are, on the
  P^3 side, the sets of Legendrian lines through a 2-parameter point set. The incidence roles are swapped, and over R there is
  no duality exchanging them, so neither result implies the other. The L^2 behaviour is also opposite: for their lines the
  cone through a point is a flat pencil and an L^2 bound with log loss fails (arXiv:2311.14667 proves L^{4/3}); inside Z the
  cone is curved and L^2 holds with log^3.
- Zahl's survey (arXiv:2512.09397, Section 4.1) presents the same quadric Z = {ad - bc = 1} in R^4 with delta^-3 tubes (many per
  direction, a thickened cone of delta^-1 tubes through each point) as a near-miss example for Kakeya in R^4. Theorem Q is the
  one-tube-per-direction counterpart: inside Z the tubes cannot compress beyond log^3.
- The current Kakeya dimension bound in R^4 is unchanged by this note.

## Files
- code/sk_a.py (program A, Python): Part 1 exact-rational check of Proposition 1, Part 2 exact incidence counts for Lemma I on
  structured and adversarial label families, Part 3 F_q enumeration, exhaustive minima for q = 2, 3. Output code/sk_a_out.json.
  code/sk_a.log is the log of a later re-run that was paused (load governor) during Part 2; sk_a_out.json is the complete
  output of the run the results come from.
- code/sk_a_fix.py: Proposition 1 with alpha != 1 (Part 1b) and dump of A's minimal F_q sets (sk_a_fq_sets.json).
- code/sk_b.mjs (program B, JavaScript, written separately): BigInt-rational check of Proposition 1, independent recount of
  every adversary configuration of A, its own exhaustive F_q minima and validation of A's sets, local search for q = 5, 7.
- referee/ref_check.py (the referee's program, written from scratch, imports nothing from A or B): every pair of lines with
  distinct directions for q = 2, 3, 5, 7, exhaustive minima for q = 2, 3, a 120 s MILP for q = 5, 7, and its own incidence counts.

Key RESULT lines:

    A  RESULT part1 criterion pairs=2832 meeting=1416 agree=2832 fails=0
    A  RESULT part1b criterion pairs=3827 meeting=1916 fails=0 red_sign_fails=1921 red_ratio_fails=1399
    B  RESULT B1 criterion pairs=2809 meeting=1426 fails=0 red_ratio_fails=1162
    B  RESULT B2 recount N=8:952=A N=12:3298=A N=16:7918=A N=24:27064=A N=32:64878=A
    B  q=3 exhaustive_min=19 A_set_union=19 A_set_valid=ok
    R  RESULT F exhaustive q=2 choices=1 min_kakeya=6 dvir_bound=5 ok=True
    R  RESULT F exhaustive q=3 choices=65536 min_kakeya=19 dvir_bound=14 ok=True
    R  RESULT F milp q=5 best=73 dual_bound=43.0 ; q=7 best=212 dual_bound=70.0 (not optimal; lower bounds stay 55 and 140)

The "red" counts are deliberately wrong criteria (sign flip, alpha/alpha') that must fail; they do.
Incidence counts are evidence only (I delta^3 stays bounded, no log growth seen up to N = 96); Lemma I is the proof.

## How to re-run
Python 3 with numpy (scipy and ortools only for the optional MILP / CP-SAT parts), Node 18+.

    cd code
    python3 sk_a.py sk_a_out.json 2,3      # Parts 1-3 for q = 2, 3 (minutes); add 5,7 for the long solver runs
    python3 sk_a_fix.py                    # Part 1b and the F_q set dump (reads sk_a_out.json)
    node sk_b.mjs                          # program B (reads sk_a_out.json and sk_a_fq_sets.json)
    cd ../referee
    python3 ref_check.py 120 > ref_check.log   # about 4 minutes; argument = MILP seconds per q in {5, 7}, 0 skips it

## Status
Internal referee (fresh, did not write the proofs): Proposition 1, Corollary Q-dim and Theorem Qq accepted; Lemma I, Theorem Q
and Corollary QS accepted with fixes, all applied. Not peer reviewed, not in Lean. Released under CC BY 4.0 with the rest of
this repository. Corrections and pointers to earlier statements are welcome.
