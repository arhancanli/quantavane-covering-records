# Union-closed sets: an entropy-Lovasz functional, exact identities, and a 12-set family that kills every level-deletion rule

Released 19 December 2026. Status: checked by two independent programs and by an internal referee who wrote none of the
claims; NOT peer reviewed. Nothing here proves or refutes Frankl's union-closed sets conjecture, and the best known constant
is unchanged.

## Setting
F is a finite family of sets with union U, m = |F| >= 2, A a uniformly random member, p_x = P(x in A), f(S) = H(A n S)
(Shannon entropy, nats). Order the distinct frequencies q_1 > q_2 > ... > q_L > 0; the levels are L_j = {x : p_x = q_j},
S_j = L_1 u ... u L_j, delta_j = q_j - q_{j+1} (q_{L+1} = 0). Then I(F) = sum_j delta_j f(S_j) is the Lovasz (Choquet)
extension of f at the frequency vector p, and

    W(F) = 2 I(F) - ln m.

OW ("W(F) >= 0 for every union-closed F") implies Frankl's conjecture: f(S) <= ln m and sum_j delta_j = q_1 give
I(F) <= q_1 ln m, so W(F) >= 0 forces q_1 >= 1/2. OW is OPEN. A trace F|Y is the set {A n Y : A in F} with the uniform law.
A natural way to prove OW is induction by deletion: find a set Z of points with W(F) >= W(F|(U - Z)). The rules tested:
- DL-point: some single point x works.
- LEVEL-DL: some single level L_i works. BLOCK-DL: some nonempty proper union of levels works.
- TOPSPLIT: W(F) >= min(W(F|L_1), W(F|U - L_1)). BOTSPLIT: the same at the bottom level. ORCH: OR over every prefix split
  S_i. ORALL: OR over every split U = Z u X.

## Proved (by hand, re-proved line by line by the referee, and checked numerically by two programs)
**Theorem ID (block-deletion identity; any finite family, any Z, X = U - Z).** With nu the law of A n X on F|X,
W(F) = W_nu(F|X) + 2 T1(Z) - H(A_Z | A_X), where T1(Z) = sum_j delta_j H(A_{Z n S_j} | A_{S_j - Z}). So the deletion margin
W(F) - W(F|X) splits into a deleted-block term and a measure-change term W_nu(F|X) - W(F|X). No union-closedness is used.

**Theorem PI (pair identity; any family, any split U = Z u X).** W(F) = W_nu(F|X) + W_mu(F|Z) + Delta with
Delta = I(A_X; A_Z) - 2 sum_j delta_j I_j and I_j = I(A_{S_j n X}; A_{S_j n Z}).
**Lemma AB.** Delta = sum_j (1 - 2 q_j)(I_j - I_{j-1}) with 0 = I_0 <= I_1 <= ... <= I_L = I(A_X; A_Z).

**Proposition PK (pair killer, all d >= 1).** P_d = {{a},{b}} u {{a,b} u T : T subset of [d]}, m = 2^d + 2, is union-closed and
W(P_d) = (2^d/m) ln(m/2^d) = ln(1+x)/(1+x) with x = 2^{1-d}, while W(P_d|{a,b}) = (ln 3)/3 and W(P_d|[d]) = 0.
At d = 3 the complementary-pair sum 2W - W(P_3|{a,b}) - W(P_3|[3]) = -0.009174414119968 < 0, so the pair rule fails exactly for
d >= 3, and any weighted pair rule needs weight below 6/(m ln 3) < 5.47/m on the losing side: every fixed-fraction weight fails
for large d.

**Proposition KB.** On K_d = {empty} u {a u T : T in 2^[d]} (g = 2^d, m = g + 1) the point-deletion margins have the closed form
m Delta(apex) = A(g) = (g - 1) ln(1 + 1/g) - ln g/(g + 1), m Delta(base) = A(g) - (2(g+1)/(g+2)) A(g/2) <= -0.4426 for g >= 32.
Hence every deletion measure built from p, s or h(p) fails for all large d; the first failures of the weights p, p^2, p^4, p^8
are at d = 4, 6, 17, 257 (checked to 80 + d digits).

**Proposition EB (equal-frequency block cones).** Let B be union-closed and equal-frequency (every point of U_B in beta_1 of
its beta members) with top t, and G union-closed with the empty set in G, g = |G| >= 2, on a disjoint ground. The cone
B |x G = (B - {t}) u {t u h : h in G} is union-closed (if b u b' = t, the union t = t u empty is in the family because the
empty set is in G). With m = beta - 1 + g, c = g/m, q_1 = (beta_1 - 1 + g)/m and H(T) = ln m - c ln g:
L_1 = U_B, F|U_B = B, F|U_G = G, and

    W(B |x G) = c^2 W(G) + (2 q_1 - 1) H(T) - c(1 - c) ln g.

**Theorem KK (infinite killer family).** For k >= 7 let F_k = T(k, k-1, 0) |x T(k, k-1, 1), where T(n, r, e) is the family
of subsets of [n] of size >= r, plus the empty set if e = 1 (m = 2k + 2, n = 2k). F_k has exactly two levels and
W(F_k) = (k/(k+1)) ln(2(k+1)) - ((k+2)/(2(k+1))) ln(k+2) < W(F_k|L_2) < W(F_k|L_1). So deleting EITHER level strictly raises W,
and TOPSPLIT, BOTSPLIT, BLOCK-DL, LEVEL-DL, ORALL and ORCH all fail at F_k. Exact for every k >= 7: the analytic bound covers
k >= 9; k = 7, 8 use the integer certificates 3^23 > 2^36 and 10^13 > 18^10. The threshold is sharp on the diagonal: for
k = 3..6, W(F_k) > W(G).

**Proposition BC3.** TOPSPLIT holds strictly on every cone {a},{b} u {{a,b} u h : h in G} (G union-closed, empty set in G).
**Lemma U.** If the top level has frequency 1, TOPSPLIT holds with slack max(W(F), 0). (Only this direction is proved.)

## The killers (exact W; every sign certified by interval arithmetic and an integer comparison)
**F\*** (the smallest found): the four 3-subsets of {1,2,3,4}, together with {1,2,3,4} u S for S = empty, each of the six
5-subsets of {5,...,10}, and {5,...,10}. Twelve sets on 10 points, union-closed. Levels: 11/12 on {1..4}, 1/2 on {5..10}.

    W(F*) = (5/6) ln 3 = 0.915510240557,  W(F*|{1..4}) = (3/5) ln 5 = 0.965663,  W(F*|{5..10}) = (3/2) ln 2 = 1.039721.

Certificates: 3^25 = 847,288,609,443 < 5^18 = 3,814,697,265,625 and 3^5 = 243 < 2^9 = 512. Both level deletions raise W
(margins -0.124210530283 and -0.050152506904), so every level rule above fails. No single-point deletion raises W (all 10
margins >= 0, best +0.079329), so DL-point holds at F*.

| family | m, n | W(F) exact | level-deletion margins | best point margin |
|---|---|---|---|---|
| F* | 12, 10 | (5/6) ln 3 = 0.915510240557 | -0.124210530283, -0.050152506904 | +0.079329 |
| F13 | 13, 9 | (9/13) ln 13 - (84/169) ln 7 = 0.808536226641 | -0.025425265811 (twice) | +0.127801 |
| F48 | 48, 11 | (23/6) ln 2 + (23/24) ln 3 - (301/384) ln 43 = 0.761668586433 | -0.025559344758, -0.432838 | +0.293404 |
| F27 | 27, 9 | (515/243) ln 3 - (608/243) ln 2 = 0.594040505694 | TOPSPLIT slack -0.003212650715 | +0.206049 |
| F_7 | 16, 14 | (7/2) ln 2 - (9/8) ln 3 = 1.190076307208 | -0.030604013534, -0.369505 | +0.073545 |
| F_8 | 18, 16 | (1/3) ln 2 + (16/9) ln 3 - (5/9) ln 5 = 1.290005399800 | -0.091545655997, -0.418947 | +0.064899 |

The families F13, F48, F27 are built and checked in referee/uc56/r56.py and lane/ex56.py.

## Dead rules (FALSE, two programs, exact certificates)
TOPSPLIT, BOTSPLIT, BLOCK-DL, LEVEL-DL, CHAIN-DL (prefix/suffix deletion), ORCH, ORALL; also the complementary-pair rule,
every weighted pair rule with a fixed losing-side weight (Prop PK), and every p-, s- or h(p)-type point-deletion measure (Prop KB).
These rules had 0 failures on all labelled families with n <= 4 and on hundreds of thousands of random and adversarial
families with n <= 10. Those finite "0 failures" were true for the banks searched, but the rules are false: the smallest
killer found has n = 10.

## Conjectures, with their finite data (candidates, not results)
**DL-point.** Every union-closed F with m >= 2 has a point x with W(F) >= W(F|(U - {x})). (DL-point implies OW, hence
Frankl, by induction on |U|.) Finite check: on 97 equal-frequency cone families (the 49 F_{k,l} = T(k,k-1,0) |x T(l,l-1,1) with
3 <= k, l <= 9, and 48 nested cones T(n1,r1,0) |x (T(n2,r2,1) |x T(n3,r3,1))), all union-closed, the level rules are killed
18 times (BLOCK-DL) and 28 times (TOPSPLIT), and DL-point is killed 0 times; the minimum best-point margin is +0.044536001572
at F_{7,9} (m = 18, n = 16). Two independent programs agree (lane/dlp56.py and referee/uc56/r56b.py).

**S-DOM-EQ.** In every equal-frequency union-closed family (all points in the same number c of members), for every integer
t < n/2: #{T in F : |T| <= t} <= #{T in F : |T| >= n - t}. This implies that the average member size is at least n/2, hence
Frankl for such families. Data: 0 failures on ALL labelled equal-frequency union-closed families with full support on
n <= 6 points (2, 4, 12, 58, 2,202 and 2,800,932 families for n = 1..6), two independent enumerators that produce the
identical n = 6 set. For n <= 6 the minimum common frequency is exactly 1/2, and c = m/2 occurs only at m = 2, 4, ..., 2^n
(all 203 equality families at n = 6 are power sets up to twins). For single-generator families over an abelian group,
S-DOM-EQ follows from the erosion bijection of Aaronson, Ellis and Leader.

## What is new and what is known
New (elementary; statements about the functional W, which we did not find in the literature below): Theorem ID, Theorem PI,
Lemma AB, Prop PK, Prop KB, Prop EB, Theorem KK, the killer families and the falsity of the level-deletion rules, the
conjectures S-DOM-EQ and DL-point with their data, and the n <= 6 equal-frequency tables.
Known, and credited: the entropy method for union-closed families is Gilmer's (arXiv 2211.09055), developed by
Alweiss, Huang and Sellke (2211.11731), Chase and Lovett (2211.11689), Sawin (2211.11504), Yu (2212.00658) and Cambie
(2212.12500); those works bound H(A u B) for independent members and do not use a Lovasz/Choquet level functional. Known
facts used: a union-closed family with a member of size 1 or 2 satisfies Frankl (Sarvate-Renaud), and the single-generator
stochastic dominance comes from the erosion bijection of Aaronson, Ellis and Leader (arXiv 2010.08795); the twin lemma is the W-version of Poonen's
blocks. Cone constructions of union-closed families are standard; the cone B |x G itself is not claimed as new.

## How to re-run
Python 3 with numpy and mpmath. Each program runs in seconds to a minute and uses < 400 MB.
```sh
cd referee/uc56   && python3 -I r56.py r56.log && python3 -I r56b.py && python3 -I r56c.py   # killers, Prop EB, Theorem KK, DL-point on 97 families
cd ../uc52_55     && python3 -I fstar.py      # F*, F_7, F_8, F_9 (compare fstar.log)
python3 -I ref_uc.py                          # identities ID, PI, AB on 5,338 families; Prop PK, Prop KB (about 1 min)
python3 -I enum_eq.py                         # all equal-frequency families n <= 6 and S-DOM-EQ (about 50 s)
python3 -I do3_adv.py 300 5                   # adversary against the double-oracle deletion mix (300 s)
cd ../../lane     && python3 -I ex56.py       # the lane's exact checker for UC-56 (compare ex56.log)
python3 -I dlp56.py                           # DL-point on the 97 families (compare dlp56.log)
python3 -I chk54.py; python3 -I chk55.py      # the lane's independent checkers for ID and PI/PK (compare the .log files)
```
lane/chk53.py enumerates the equal-frequency families (its n = 6 array, about 22 MB, is not included; the program rebuilds
it), and lane/chk_sdom53.py tests S-DOM-EQ on that array. lane/dbl52.log and lane/fac52.log are the logs of the
double-oracle and adversarial factory runs for the deletion-measure game (candidates only).

## Left out
The 1.95-million-family TOPSPLIT anatomy and its claimed equality structure (one program, not re-checked), and the large
factory banks (candidates, not results).
