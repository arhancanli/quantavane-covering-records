# Erdos-Szekeres: one line splits every pentagon-free set, and no bounded number of lines can work from n = 7 on

Released 19 December 2026 (work of 18 December). Hand proofs re-proved line by line, and every computation re-run with its own
code, by an internal referee who wrote none of the claims; each computer statement has two independent programs. Not peer
reviewed. Nothing here proves ES(n) for any new n.

ES(n) is the least N such that every N points in general position in the plane contain n points in convex position (an
n-gon). Erdos and Szekeres conjectured ES(n) = 2^(n-2) + 1; it is known for n <= 6 (ES(6) = 17, Szekeres-Peters 2006), and
ES(n) <= 2^(n+o(n)) (Suk 2017). A k-cup (k-cap) is a k-point chain, in x-order, whose consecutive triples all turn left
(right). E_n denotes the Erdos-Szekeres construction (1960/61): 2^(n-2) points, no n-gon, made of n-1 cups-caps blocks
T_0, ..., T_(n-2), |T_i| = C(n-2, i), placed along a steep cup.

## Definitions
- LINESPLIT(n): every n-gon-free set S is cut by a straight line (missing S) into two sides that are both (n-1)-gon-free.
  LINESPLIT(n) for every n would give ES(n) = 2^(n-2) + 1 by induction, since each side has at most 2^(n-3) points.
- k-line split: a 2-colouring of S constant on the cells of an arrangement of k lines, with no monochromatic (n-1)-gon.
- Profile of a point p: (cL, kL, cR, kR) = longest cup ending at p, cap ending at p, cup starting at p, cap starting at p.
  A profile rule of a type (for example (cL, kR)) is one 2-colouring of profile values used on every n-gon-free set.
- Type a (2 <= a <= n): no a-cup and no (n+2-a)-cap; m_a(S) = largest type-a subset of S (in a given sweep direction).
- t*(S) = least t such that weights y_A >= 0 on type sets cover every point with weight >= 1 and give each type total
  weight <= t. FPART*(n): t*(S) <= 1 for every n-gon-free S in every sweep order.
- SUMMAX(n): |S| <= m_2(S) + ... + m_n(S) for every n-gon-free S in some sweep direction (SUMMAX*: in every direction).

## Results
**Theorem 1 (LINESPLIT(5), computer-assisted, exhaustive).** Every pentagon-free set in general position is cut by a line
into two parts with no convex quadrilateral. Every pentagon-free set has at most 8 points (ES(5) = 9), and every order type of
<= 8 points is realisable (Goodman-Pollack 1980), so it suffices to check all pentagon-free rank-3 signotopes: 54, 496, 4,262
and 19,870 on 5, 6, 7 and 8 elements (0 on 9). All of them split. Three separately written programs agree on the counts and
on 0 failures. Controls: without pruning the enumerators give 2, 8, 62, 908, 24,698, 1,232,944 signotopes on 3..8 elements
(OEIS A006245); asking for triangle-free sides makes every set fail, as it must.

**Theorem 2 (LINESPLIT(n) is false for every n >= 7; hand proof).** For n >= 7 the set E_n has no line cutting it into two
(n-1)-gon-free sides. Proof idea: (Lemma B) any two neighbouring blocks T_a and T_(a+1) together contain an (n-1)-gon (an
(a+1)-cup of T_a closed by an (n-a-2)-cap of T_(a+1)), so a good split never leaves two neighbouring blocks whole on one side.
(Lemma D) Then one can pick one point per block so that the side changes at least ceil((n-2)/2) times along the chain of
blocks. These representatives form a cup, and a line meets a cup in at most two places, so at most 2 changes are possible.
Hence ceil((n-2)/2) <= 2, i.e. n <= 6. Certificates: E_7 (32 integer points) and E_8 (64 points) have 496 and 2,016 distinct
line partitions and none is good; also the 32-point set etv_7_7_7. At n = 6 the bound is tight: on both realisations of E_6
we computed (ours and the referee's) there is exactly one good line split.

**Theorem 3 (bounded numbers of lines; hand proof).** If E_n has a k-line split, then n <= 4k + 2. So every split rule that
uses a bounded number k of lines, and asks only that both colour classes be (n-1)-gon-free, fails for n >= 4k + 3. (Same
proof: each colour change between consecutive representatives needs one of the k lines, and each line gives at most 2.)
On E_7, 2-line splits do exist (68 XOR and 38 wedge colourings), so the first case k = 2 is open for n = 8, 9, 10.

**Theorem 4 (no profile rule at n = 5; two programs, exhaustive).** No profile rule of type (cL, kR), (cL, kL), (cR, kR) or
(cL, cR) splits every pentagon-free set into two quadrilateral-free classes. For (cL, kR) one 8-point set suffices:
(0,9994000) (1000,9994833) (2000,10000000) (3000,9997500) (4000,9996333) (5000,9993500) (6000,10000000) (7000,9988833).
It has no pentagon and no collinear triple; points 2, 3, 4, 5 (0-based) form a convex quadrilateral with (cL, kR) = (3, 3)
at all four, so every (cL, kR) rule makes it monochromatic. The other types use 3, 3 and 14 eight-point sets
(runs/es16_20261218/es16_core_*_n5.json). Proposition 5 (hand): in a pentagon-free set no convex quadrilateral has four
vertices with equal full profiles.

**Weighted route (route FPART).**
- Proposition 6 (hand). FPART*(n) => FPART(n) => SUMMAX(n) in the same direction => ES(n) = 2^(n-2) + 1. (The step
  FPART => ES was released on 18 December in es-half-hexagon-20261218.)
- Theorem 7 (computer, exact). FPART*(5) holds for every pentagon-free signotope (N <= 8), so for every pentagon-free point
  set in every sweep order: the largest t* is 3/7, 4/7, 5/8, 3/4, 7/8, 1 for N = 3..8, with exact rational primal and dual
  certificates. Two programs (ours for N <= 8, a second of ours for N <= 7, the referee's own exact LP for N = 6, 7, 8).
  This is a weighted re-proof of ES(5) = 9.
- Theorem 8 (exact certificate). For the 16-point hexagon-free set S16 (released in es-half-hexagon-20261218) in its
  x-order, t* = 1 exactly, but only fractionally: no integral cover with one set per type exists, and a 19-column fractional
  cover (runs/es18_20261218/cert_S16.json) attains 1. So FPART*(6) cannot be certified by integral covers in every order.
- Proposition 9 (exact). Uniform weights are not always the worst case: a hexagon-free 5-point signotope has
  t* = 12/31 > 5/13 = N / (m_2 + ... + m_6), certified by z = (3,3,2,2,2)/31.
- **Conjecture (SUMMAX).** |S| <= m_2(S) + ... + m_n(S) for every n-gon-free S. It holds on every set we tested: all
  pentagon-free signotopes, all hexagon-free signotopes on <= 7 elements, S16, E_6, E_7 and the sets etv_6_6_6, etv_7_7_7.
  By Proposition 6 it would imply the Erdos-Szekeres conjecture. It says that every extremal n-gon-free set contains an
  extremal cups-caps set of every type.

## What is new and what is known
- Known and used, not claimed: the cups-caps theorem and its recursion (Erdos-Szekeres 1935); the construction E_n (Erdos-
  Szekeres 1960/61); reading the cups-caps recursion as a partition into lattice-path classes, with its weighted corollary,
  is folklore (Moshkovitz-Shapira, arXiv 1206.4001; the ending-rank encoding of Hu-Shao-Shen, arXiv 2611.29344).
- Closest work: J. Baek and M. Balko, "The Erdos-Szekeres Conjecture Revisited", SoCG 2025, LIPIcs 332, paper 13
  (doi 10.4230/LIPIcs.SoCG.2025.13). They call A deep below B when y(A) < y(B), B lies above every line through two points
  of A and A lies below every line through two points of B; a set is decomposable if it splits recursively this way down to
  single points. Their Theorem 8 proves the conjecture for decomposable sets, by an induction that carries cap size, cup size
  and gon size together (bound: sum over i from k-a+2 to u of C(k-2, i-2)). E_n is itself decomposable (peel off the top block
  T_(n-2); it is deep above the rest), so E_n has a recursive split by horizontal lines. Theorem 2 shows that no line split of
  E_n, n >= 7, keeps both sides (n-1)-gon-free. In other words, a line-split induction has to carry cup and cap sizes as
  theirs does: the gon size alone is not preserved, and by Theorem 3 not by any bounded number of lines. This does not touch
  their theorem; it explains why its parameter triple is needed, and closes the gon-only line-split route to ES in general.
  SUMMAX sums a set's own maxima m_a against the same binomial row that their bounds use; we did not find it stated in their
  SoCG paper (whose proof of Theorem 8 is omitted there), and we present it as a conjecture.
- New, as far as two literature searches found (not exhaustive; the Morris-Soifer survey was not re-read): the statement
  LINESPLIT and Theorems 1-4, Proposition 5, Theorems 7-8, Proposition 9 and the SUMMAX conjecture.

## Not claimed
No new value of ES(n). LINESPLIT(6) is open (one program finds no failure among all hexagon-free signotopes on <= 9
elements; not refereed, not claimed). The 2-line case for n = 8, 9, 10 is open. SUMMAX and FPART*(n) for n >= 6 are open.

## Files
- code/: es16_profile.py, es16_verify.py (Theorem 4, two programs); es16_linesplit.py and es17_splitA.c (Theorem 1);
  es17_lineB.py and es17_splitA.c (Theorems 2-3, two programs on E_7); es18_fpart.py, es18_fpart2.py, es18_uw.py (Theorems
  7-8, Proposition 9).
- code/referee_es16_18/: the referee's own programs (ref.c: signotope enumerator and line-split test with exact integer
  orientations; build_en.py: an independent E_n; checkA.py; lp.py, lp8.py: exact LPs) and its RESULT log results.log.
- runs/es16_20261218/: the 8-point core (core_cLkR_n5_real.txt, columns 2-3 are x, y), the other cores, logs.
- runs/es17_20261218/: E4-E8.txt (integer points, third column = block), S16_xy.txt, logs (A_* = es17_splitA.c,
  B_* = es17_lineB.py; A_sig5.log is Theorem 1).
- runs/es18_20261218/: exact certificates cert_*.json, logs of both programs, red17.txt (a 17-point control that must fail).
- runs/constructions/etv_7_7_7.txt.

## How to re-run (Python 3 with numpy, scipy >= 1.9, python-sat; a C compiler; all from this folder)
    cd runs/es17_20261218 && cc -O2 -o splitA ../../code/es17_splitA.c
    ./splitA sig 5 5 9                     # Theorem 1: ngon_free 54/496/4262/19870/0, no_split=0 (seconds)
    ./splitA sig 5 5 8 sidegon 3           # control: every set must fail
    ./splitA pts E7.txt 7; ./splitA pts E8.txt 8; ./splitA pts ../constructions/etv_7_7_7.txt 7   # Theorem 2: good=0
    python3 ../../code/es17_lineB.py es 7 --write E7_check.txt | tail -1                          # second program
    ./splitA pts2 E7.txt 7                 # 2-line colourings of E_7
    cd ../.. && python3 code/es16_linesplit.py   # Theorem 1, first program: sets_tested=24132 LINESPLIT=HOLDS
    cd runs/es16_20261218 && for t in cL_kR:03 cL_kL:01 cR_kR:23 cL_cR:02; do python3 ../../code/es16_verify.py es16_core_${t%%:*}_n5.json --universal ${t##*:}; done; cd ../..
    python3 code/es18_fpart.py sig 8 5; python3 code/es18_fpart2.py sig 7 5            # Theorem 7
    python3 code/es18_fpart2.py cert runs/es18_20261218/cert_S16.json                    # Theorem 8
    cd code/referee_es16_18 && cc -O2 -o ref ref.c
    ./ref sig 99 8; ./ref sig 5 9 s5; ./ref sig 6 8 s6; ./ref sig 5 8 none 3              # counts, Theorem 1, controls
    for n in 5 6 7 8; do python3 build_en.py $n; ./ref pts myE$n.txt $n | tail -2; done   # independent E_n
    awk '{print $2,$3}' ../../runs/es16_20261218/core_cLkR_n5_real.txt > core.txt; python3 checkA.py
    python3 lp.py; python3 lp8.py          # exact LPs (needs the s5/s6 dumps written by ./ref sig above; lp8 ~3 min)
Expected RESULT lines are in the logs next to each input and in code/referee_es16_18/results.log.

Licence CC BY 4.0. Quantavane (quantavane.com).
