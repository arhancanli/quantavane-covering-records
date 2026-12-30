# Erdos-Szekeres for hexagons: the halving step holds up to 12 points, and a 16-point set kills the fixed-direction cup-cap partition

Released 18 December 2026. Checked by two independent programs and an internal referee; not peer reviewed.

ES(n) is the least N such that every N points in general position in the plane contain n points in convex position (an
n-gon). Erdos and Szekeres conjectured ES(n) = 2^(n-2) + 1; it is known for n <= 6 (ES(6) = 17, Szekeres-Peters 2006).
A k-cup (k-cap) is a k-point chain, in x-order, whose consecutive triples all turn left (right).

**Note of 30 December 2026.** For point sets, Theorem 3 below is contained in a stronger result of Grenfell and coauthors, "Halving fails for convex polygons" (https://hexagonmath.org/pdf/2612.08913v1, December 2026): by their Theorem 4 every hexagon-free set of at most 15 points can be partitioned into two pentagon-free subsets. They also show that the partition SPLIT2(n) fails for every n >= 6, and that a weighted version of HALF(7) fails. We thank Martin Balko for pointing this out. We have not checked their proofs. Theorem 3 here is stated for 3-signotopes, which are more general than point sets.

## Definitions (for an n-gon-free set S)
- HALF(n): S has an (n-1)-gon-free subset of size at least |S|/2.
- SPLIT2(n): S = A u B with A and B both (n-1)-gon-free (so SPLIT2 implies HALF: take the larger class).
- CHI_m(n): the m-gons of S can be coloured with 2^(n-m) colours so that no colour class contains an m-gon. QUAD(n) = CHI_4(n).
- PART*(n): in the x-order of S (every direction), S = P_2 u ... u P_n with P_a free of a-cups and (n+2-a)-caps.
HALF, SPLIT2, CHI_m and QUAD are affine-invariant (no direction is chosen); PART* is not.

## Results
**Theorem 1 (PART*(6) is false for point sets).** The 16 integer points in `runs/es14_20261218/ce16_real.txt` are in general
position (no three collinear, distinct x), contain no convex hexagon (largest convex subset 5), and in their x-order admit no
partition P_2 u ... u P_6 as in PART*. Counting forces the class sizes 1, 4, 6, 4, 1; exactly 31 six-point subsets have no
4-cup and no 4-cap, and none of them leaves a disjoint 4-cup and 4-cap. Checked under both sign conventions.

**Proposition 2.** FPART(n) implies ES(n) = 2^(n-2) + 1, where FPART(n) says: every n-gon-free S has weights y_A >= 0 on sets
A of type a (no a-cup, no (n+2-a)-cap), total weight at most 1 per type, every point covered with weight at least 1.
Proof: by the cups-caps theorem (Erdos-Szekeres 1935: no a-cup and no b-cap gives at most C(a+b-4, a-2) points), a type-a set
has at most C(n-2, a-2) points, so |S| <= sum_A y_A |A| <= sum_a C(n-2, a-2) = 2^(n-2).

**Proposition 4.** If HALF(n) holds for every n, then ES(n) = 2^(n-2) + 1 for every n (induction from ES(4) = 5:
|S| <= 2 mf_(n-1)(S) <= 2 * 2^(n-3)). HALF(7) alone, with ES(6) = 17, gives ES(7) <= 33, which is the conjecture at n = 7.

**Theorem 3 (HALF(6) up to 12 points).** Every hexagon-free 3-signotope on N <= 12 elements, hence every hexagon-free set of
at most 12 points in general position, has a pentagon-free subset of at least N/2 points.
- Program 1 (`code/es14_half_cegar.py`, cup/cap convexity, CaDiCaL): outer UNSAT at N = 10, 11, 12.
- Program 2 (`code/es15_cegar2.py`, written separately from the definitions: chirotope, inside-triangle and Caratheodory
  convexity, Glucose): outer UNSAT at N = 9..12. For N <= 8 the statement is trivial (any 4 points are pentagon-free).
- Certificates `runs/es15_20261218/half_fam_N{9,10,11,12}_n6.json`: 32 index sets T each, all of size >= ceil(N/2), such that
  [signotope + no hexagon + every T contains a pentagon] is UNSAT. Any SAT solver can re-check them. Control: at N = 12,
  dropping the last 4 sets makes the formula SAT. The referee's own SAT encoding (`referee/ref_es.py`) confirms all four.
- N = 13 also came out UNSAT, but by one program only; it is not claimed here.

**Proposition 5.** HALF(5) holds for every pentagon-free set: |S| <= 8; if |S| >= 7 then S is not in convex position, so some
point lies in a triangle of three others, and these 4 points contain no convex quadrilateral. HALF(n) is trivial when |S| <= 2n-4.

**Proposition 6.** For m in {4, 5, 6}: CHI_m(n) for every n implies ES(n) = 2^(n-2) + 1 (each colour class has at most
ES(m) - 1 = 2^(m-2) points). Iterated SPLIT2 gives CHI_m; the fractional version (average class size) also suffices.

**Theorem 7 (the Erdos-Szekeres construction splits, every n).** The construction E_n = T_0 u ... u T_(n-2), |T_i| = C(n-2, i)
(Erdos-Szekeres 1960-61), satisfies SPLIT2(n), HALF(n) with equality, CHI_m(n) for every m >= 4, and QUAD(n): a perfect
packing of E_n into 2^(n-4) quadruples, each a triangle with one point inside. This rests on the classical block lemma, used
as stated in Morris-Soprunova (Bull. AMS 37, 2000, Sec. 2): T_i has no (i+2)-chain of the first kind and no (n-i)-chain of the
second kind, and a convex polygon whose lowest-index block is T_i and highest-index block is T_j (i < j) meets T_i in a chain
of the first kind, T_j in a chain of the second kind, and every block in between in at most one point. Proof: split each
block by the cups-caps rule (E = right ends of (i+1)-chains of the first kind; Erdos-Szekeres 1935): T_i = T_i^R u T_i^B of
sizes C(n-3, i) and C(n-3, i-1). A red polygon spanning blocks i < j has at most (i+1) + (n-j-2) + (j-i-1) = n-2 points, and at
most n-3 inside one block; a blue one at most i + (n-j-1) + (j-i-1) = n-2. Iterating r times on the first kind and s times
on the second (r + s = n-4) leaves 2^(n-4) parts of four points with polygons of at most 3 points. Pascal's rule
C(n-2, i) = C(n-3, i) + C(n-3, i-1) is the 2-colouring.

**Observation 8 (checked from the integer points).** On the 16-point set of Theorem 1 (465 convex pentagons), SPLIT2(6) holds
with colouring 1111011110000000 and QUAD(6) with 3332132221110000 (point i gets the i-th digit). On the realised 32-point
7-gon-free set `runs/constructions/etv_7_7_7.txt` (39,648 convex hexagons), SPLIT2(7) holds with
11111011101101001101001000100000. The referee re-checked these three. Checked by one program only (`code/es15_beds.py`):
etv_6_6_6 SPLIT2(6) 1111011010010000 and QUAD(6) 2333003021211201; etv_7_7_7 QUAD(7) 26575547756266724433323410111000.

None of this proves ES(n) for a new n. It says the halving step that the Erdos-Szekeres construction suggests survives
the set on which the fixed-direction cup-cap partition fails.

## Prior work
Erdos-Szekeres (1935, 1960-61); Szekeres-Peters (2006, ES(6) = 17); Morris-Soprunova (2000, survey); Erdos-Tuza-Valtr
(ES is equivalent to the cup-cap threshold formula); Baek-Balko, "The Erdos-Szekeres Conjecture Revisited", SoCG 2025
(LIPIcs 332, paper 13): split k-gons, the conjecture for decomposable sets (the nearest notion to PART), and an abstract weak
7-gon threshold above 33, so a proof of HALF(7) needs more than those weak axioms. Eppstein, "Pascal's triangle points"
(11011110 blog, 2017) already draws E_n as a Pascal triangle of cup/cap blocks; the 2-colouring reading and HALF, SPLIT2,
CHI_m, QUAD were not found in the literature we searched.

## How to re-run
Python 3 with numpy, scipy and python-sat (pysat). From this folder:
```sh
python3 -I code/es14_ce_check.py runs/es14_20261218/ce16.json 6        # Theorem 1, program 2 (PART search, largest convex subset 5)
python3 -I code/es14_realize.py runs/es14_20261218/ce16.json out.txt 40  # integer realisation, exact orientation check
cd runs/es15_20261218
for N in 9 10 11 12; do python3 -I ../../code/es15_cegar2.py $N 6 half; done   # Theorem 3, program 2
python3 -I ../../code/es15_famcheck.py half_fam_N12_n6.json            # UNSAT; with --drop 4: SAT (control)
python3 -I ../../code/es14_half_cegar.py 12 6                          # Theorem 3, program 1
python3 -I ../../code/es15_beds.py ../es14_20261218/ce16_real.txt:6 ../constructions/etv_6_6_6.txt:6 ../constructions/etv_7_7_7.txt:7
cd ../.. && python3 -I referee/ref_es.py .                              # the referee's own checks (compare referee/ref_es.log)
```
Logs of the 18 December runs are beside the files (`*.log`).

## Left out
Internal planning notes, the one-program evidence (N = 13, the fractional LP, the END_k rules, the rule factories) and the
internal referee report (it also covers other work). Nothing in the programs was edited.

AI assistance: the searches, the programs and the first write-up were produced with AI assistance and checked by
independently written programs and an internal referee; the author is responsible for every statement.
