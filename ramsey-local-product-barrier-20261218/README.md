# Ramsey colourings from products: a barrier lemma for every local 2-ary rule

Released 18 December 2026. Checked by two independent programs and an internal referee; not peer reviewed. This is a barrier (it shows a route cannot work), not a new Ramsey bound,
and it is plausibly folklore: we found no statement of it, but it is close to known product arguments.

## Setting
Seeds: 2-colourings c_i of complete graphs K_(n_i) on V_i (i = 1, 2). For u, u' in V_i let rho_i(u, u') = E if u = u', else the
colour c_i(u, u'). A 2-ary local rule is a map F from the 8 pairs {E, R, B}^2 minus (E, E) to {R, B}; the product colouring of
K on V1 x V2 gives the edge {(x, y), (x', y')} the colour F(rho_1(x, x'), rho_2(y, y')). There are 2^8 = 256 rules; Abbott's
1972 product (F(a, .) = a for a != E, F(E, b) = b) is one of them. omega_a(G) is the largest clique of colour a,
omega(G) = max over a, and P_b(G, s) the largest t such that G has s pairwise disjoint b-cliques of size t.

## Results
**Lemma LP2.** For every rule F and all seeds,
omega(G1 x_F G2) >= min{ n1, n2, min_(a,b) omega_a(G1) omega_b(G2), min_(a,b) omega_a(G1) P_b(G2, omega_a(G1)),
min_(a,b) P_a(G1, omega_b(G2)) omega_b(G2) }.
Proof sketch: four kinds of monochromatic templates (a fibre {x} x V2; a product of an a-clique and a b-clique; an a-clique
with pairwise disjoint b-cliques as fibres; and its mirror). If neither fibre template applies, F(E, .) and F(., E) are
bijections; a constant row or column of M = (F(a, b)) gives a disjoint-fibre template; otherwise M is the diagonal pattern and
in each of the four bijection cases a product template applies. All 256 rules are killed this way; without the product
templates exactly 8 survive, without the disjoint-fibre templates exactly 16.

**Corollary LP2.1 (balanced products are multiplicative).** Write m_i = omega(G_i). Fix beta > 1 and theta in (0, 1] with
(1 + theta) H2(theta/(1 + theta)) < log2 beta. With h(theta) = (1 + theta) H2(theta/(1 + theta)): if n_i >= beta^(m_i), n_i >= 2 * 2^(h(theta) m_i) and n_i >= 2 m1 m2, then for every F
omega(G1 x_F G2) >= min( ceil(theta m1) floor(theta m2), floor(theta m1) ceil(theta m2) ).
(Both colours have cliques above theta m_i by the Erdos-Szekeres bound; greedy packing gives the disjoint fibres.)

**Corollary LP2.2.** Since n_i <= 4^(m_i), the base (n1 n2)^(1/omega) of a balanced product tends to 1: iterating
G -> G x_F G from any seed cannot keep a base above 1, for every 2-ary local rule. Fixing r - 2 coordinates reduces r-ary rules
with r fixed to the 2-ary case; only arity growing with the clique size escapes.

**Counts for q-state seeds.** If each seed carries q_i relation classes (for example cyclotomic classes) and F maps to {R, B},
the same templates kill every rule for (q1, q2) = (2, 2), (2, 3), (3, 3), (2, 4), (3, 4); at (4, 4) exactly 144 of the
2^24 = 16,777,216 rules survive (hand count 6 * 6 * 2 * 2, exhaustive count by two programs). Here "killed" means
template-killed; that a template forces a large clique for q-state seeds needs per-class clique and packing bounds, which
is a hypothesis for q > 2. The 144 survivors are candidates, not results.

## Prior work
H. L. Abbott (1972, products of Ramsey colourings); Erdos, McEliece and Taylor (1971); Xu and Radziszowski (Shannon capacity
and Ramsey numbers from products of graphs); Xu, Xie, Exoo and Radziszowski, Electron. J. Combin. 11 (2004) R35.

## How to re-run
Python 3 with numpy. From this folder:
```sh
cd code
python3 -I lp2_p1.py        # program 1: RESULT lp2_p1 rules=256 killed=256 red_noK1_survivors=8 red_noK2_survivors=16
python3 -I lp2_p2.py        # program 2: builds every template on random seeds, checks mono and size; exact omega on small products
python3 -I factory.py       # q-state counts (compare ../logs/factory.log)
cd ../referee
python3 -I ref_abel.py ../../hadamard-cyclotomic-rowsum-20261218/run/survivors.jsonl   # referee: LP2 and the q-state counts
```
`referee/ref_abel.py` is the referee's own program for this folder and for hadamard-cyclotomic-rowsum-20261218.

## Left out
Exploratory product constructions (twist and asymmetric blow-ups, both negative) and the internal referee report.
Nothing in the programs was edited.

AI assistance: the searches, the programs and the first write-up were produced with AI assistance and checked by
independently written programs and an internal referee; the author is responsible for every statement.
