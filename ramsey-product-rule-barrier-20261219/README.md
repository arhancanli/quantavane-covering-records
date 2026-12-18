# Ramsey colourings from products, part 2: the one 4-state rule that escapes the product templates, and why iterating it still fails

Released 19 December 2026. Hand proofs plus finite certificates, checked by independent programs and an internal
referee; not peer reviewed. This is a BARRIER note: it shows that families of product constructions cannot give
R(k,k) >= (sqrt 2 + eps)^k. It is not a new lower bound for any Ramsey number.

It continues [ramsey-local-product-barrier-20261218](../ramsey-local-product-barrier-20261218/README.md) (18 December):
there every local 2-ary rule on 2-colour seeds was killed by four product templates, and for 4-state seeds exactly 144 of
the 2^24 two-output rules survived the templates. This folder says what those 144 are and what happens when they are iterated.

## Setting
A 4-state colouring of K_n gives each pair a label (alpha, s): alpha in {0, 1} is the coarse colour (the Ramsey colour),
s in {0, 1} a fine bit. For 4-state graphs G, H the product G (x) H on V(G) x V(H) colours a pair by its type:
(a, E) (second coordinates equal, first pair label a), (E, b), or (a, b). The rule PHI: type (a, E) gets coarse alpha_a,
type (E, b) gets beta_b, type (a, b) gets 1 - alpha if alpha_a = beta_b, and s_a XOR t_b if the coarse colours differ.
The fine bit of the product is set by an arbitrary fine rule sigma = (f1, f2, m): f1, f2 map labels to {0, 1}, m maps label
pairs to {0, 1} (2^24 fine rules). omega_c = largest coarse c-clique; M_c = largest clique whose pairs all carry ONE label of
coarse colour c. base(G) = N^(1/(omega+1)); a construction reaching R(k,k) >= (sqrt 2 + eps)^k needs base > 1.41421 at
every large level.

## Results
**Lemma U (uniqueness).** A two-output rule on (4,4)-state seeds survives all single-level K0/K1/K2 product templates of
the 18 December note iff it is PHI after a bijective relabelling of the classes of each factor. The PHI-orbit has
6 * 6 * 2 * 2 = 144 elements, equal to the exhaustive survivor count of 18 December.

**Lemma ST and Corollary NT.** PHI is anti-corner: no "corner" (x,y), (x,y'), (x',y) is monochromatic, so every mono set of a
PHI product is a star forest. Hence rectangle (K1) templates never apply, and the star-shaped K0/K2 templates fail because
PHI breaks their rule conditions (Lemma U). So no SINGLE-LEVEL product template exists for PHI, at any level, for any seeds.

**Lemma CL (cluster).** If P_1..P_r are disjoint c-cliques of G with every cross pair of colour 1 - c, and {z_1..z_r} is a
coarse (1-c)-clique of K, then the union of P_i x {z_i} is a c-clique of G (x) K. The fine bits never enter.

**Lemma GR (grid, every sigma).** If X is a clique of one label a (coarse 1 - c) in G and Y a clique of one label b
(coarse c) in H, the grid X x Y in G (x) H is a cluster: rows are c-cliques with all other pairs 1 - c, or columns are
(1-c)-cliques with all other pairs c, depending on d = s_a XOR t_b. With CL, two more products turn the grid into a mono
clique of size |X||Y|: a TWO-level template.

**Theorem D' (squaring barrier).** Iterate G_{j+1} = G_j (x) G_j. For every fine rule sigma in D' (on each coarse class,
f1 or f2 forgets the fine bit, or the diagonal of m on the other class is constant), every 4-state seed with at least 2
vertices and every j: omega(G_{j+3}) >= w_j^2 with w_j = min(omega_0(G_j), omega_1(G_j)), and
ln base(G_{j+3}) <= 8 (1 + ln(1 + W_j)) / sqrt(W_j) with W_j = max(omega_0, omega_1), so base(G_i) -> 1.
D' has exactly 12,845,056 = (49/64) 2^24 members.

**Theorem FS (fixed-seed barrier).** Iterate G_{j+1} = G_j (x) H0. If f1(1-c, 0) = f1(1-c, 1) = v for some c and H0 contains a
pair of label (c, c XOR v), then omega_{1-c}(G_{j+3}) >= q * omega_{1-c}(G_j) (q >= 2 the size of a clique of that label), so
base -> 1. This covers exactly 12,582,912 = (3/4) 2^24 fine rules for every seed that contains all four labels.

**Lemma AS.** For every sigma, PHI is not even coarse-associative, so the fixed-seed iteration is not a regrouping of the
squaring iteration. D' and FS are about these two iterations of ONE seed rule; products of different PHI graphs and other
bracketings are not covered.

**Certificate P5 (3-ary rules).** Take the 2-colouring of K_5 by the pentagon (P5: differences +-1 one colour, +-2 the other)
and all 2^26 3-ary local rules on Z_5^3 (125 vertices; a rule assigns a colour to each of the 26 non-trivial type triples).
Exactly 16 rules have no monochromatic K7; all 16 have clique numbers (6, 6), and they form one orbit of rule 21322721 under
a group of order 96 (S_3 on coordinates, the +-1 <-> +-2 swap per coordinate, colour complement). No rule has clique
number 5 or less. Three independently written programs agree on the full 2^26 scan. Iterated (G_{j+1} = F(G_j, G_j, G_j)),
rule 21322721 has base <= 1.1958 at level 2 and <= 1.0341 at level 3 (witness cliques checked by two programs; this
iteration certificate was not re-run by the referee).

## What is new and what is known
Known: product colourings go back to Abbott (1972); Xu, Xie, Exoo and Radziszowski (Electron. J. Combin. 11 (2004) R35)
and Xu and Radziszowski use products for constructive Ramsey lower bounds; recent multicolour lower bounds (Conlon and
Ferber 2021, Wigderson 2021, Sawin 2022) are product-type constructions in three or more colours. The 2-ary barrier and
the count 144 are ours from 18 December. New here, as far as one literature search found: that the 144 are one rule (U),
the star-forest structure (ST, NT), the grid and cluster lemmas (GR, CL), the two iteration barriers (D', FS) and the P5
uniqueness certificate. These are barrier lemmas and may be folklore in part.

## Not claimed
No lower bound for R(k,k). No barrier for the fine-copying rules (15/64 of sigma under squaring, 1/4 under a fixed seed);
the missing statement is that M_0(G_j) M_1(G_j) grows faster than 8 log2 N_j. No barrier for growing-arity rules; the
tournament-lexicographic rules on more coordinates were only tested.

## Files
- `code/a20/uniq.c`: scans all 2^26 rules (Gray code, plain DFS), prints every rule with no mono K7 (`logs/uniq.out`).
- `code/a20/orbit_check.py`: survivors = the 96-orbit of 21322721. `f1.py`: rule 21322721 by two clique programs, plus reds.
- `code/a20/phi.py`, `phi2.py`, `fs.py`, `phi_common.py`: PHI squaring and fixed-seed witnesses (D', FS) by two evaluators,
  counts of D' and FS over all 2^24 sigma, associativity census. Logs in `code/a20/logs/`.
- `code/a19/`: Lemma U count (`u_check.py`), star-forest and product checks (`check2.py`), clique library (`mc.c`, `sweep3.c`,
  `a19lib.py`), the decoded rule (`invent_tlex.py`). `code/a18/`: the 18 December template factory and its survivor list.
- `referee/`: the referee's own programs: `ref_k7.c` (own Cayley build and clique search; full scan log `full.log`,
  survivors `full_surv.txt`, 1% sample `sample1pct.log`), `orbit.py` (own group action, `orbit_rules.txt`, `orbit.log`).
Rule encoding: bit index 9*T0 + 3*T1 + T2 - 1 for the type triple (T0, T1, T2), T = 0 equal, 1 difference +-1, 2 difference +-2.

## How to re-run (Python 3 with numpy; a C compiler)
```sh
cd code/a19 && cc -O3 -shared -fPIC -o libmc.dylib mc.c sweep3.c     # clique library (name kept on every OS)
python3 -I u_check.py ; python3 -I check2.py                         # RESULT u_check orbit=144 ... ; RESULT check2 mismatches=0 ...
cd ../a20 && cc -O3 -o uniq uniq.c && ./uniq > logs/uniq.out          # ~2 min: RESULT uniq rules=67108864 survivors(no mono K7)=16
python3 -I orbit_check.py                                            # RESULT orbit_check orbit=16 survivors=16 equal=True all_omega_66=True
python3 -I f1.py ; python3 -I phi.py ; python3 -I phi2.py ; python3 -I fs.py
cd ../../referee && cc -O3 -o ref_k7 ref_k7.c && python3 -I orbit.py  # RESULT orbit size=16 all66=True
./ref_k7 omega 21322721                                              # OMEGA 21322721 c1=6 c0=6
./ref_k7 full > full.log                                             # ~6-10 min: RESULT ref_k7 mode=full tested=67108864 survivors=16
```

## Left out
Exploratory data (iterated PHI from several seeds, random fine bits, growing-arity rules) that the referee did not check,
and the internal referee report. Nothing in the programs was edited.

AI assistance: the searches, the programs and the first write-up were produced with AI assistance and checked by
independently written programs and an internal referee; the author is responsible for every statement.
