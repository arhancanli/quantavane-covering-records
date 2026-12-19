# Covering design records from Quantavane

A (v,k,t) covering design is a collection of k-point blocks drawn from v points such that every set of t points lies
inside at least one block. C(v,k,t) is the fewest blocks possible. For most parameters the exact value is unknown, so
public tables record the best covering anyone has found.

These 40 coverings each use fewer blocks than the best known before them: one block fewer, except C(24,17,7), which uses
two fewer (56 against 58):

| Entry | Blocks | Previous best |
|---|---|---|
| C(41,9,2) | 27 | 28 |
| C(52,11,2) | 29 | 30 |
| C(65,14,2) | 28 | 29 |
| C(66,12,2) | 38 | 39 |
| C(67,15,2) | 26 | 27 |
| C(69,11,2) | 50 | 51 |
| C(70,21,2) | 15 | 16 |
| C(71,16,2) | 26 | 27 |
| C(75,17,2) | 26 | 27 |
| C(76,14,2) | 38 | 39 |
| C(82,18,2) | 27 | 28 |
| C(84,19,2) | 26 | 27 |
| C(87,16,2) | 38 | 39 |
| C(92,16,2) | 42 | 43 |
| C(94,14,2) | 54 | 55 |
| C(94,17,2) | 39 | 40 |
| C(96,22,2) | 25 | 26 |
| C(98,21,2) | 28 | 29 |
| C(98,22,2) | 26 | 27 |
| C(99,17,2) | 43 | 44 |
| C(36,10,3) | 80 | 81 |
| C(41,17,3) | 26 | 27 |
| C(42,12,3) | 76 | 77 |
| C(47,21,3) | 21 | 22 |
| C(49,13,3) | 81 | 82 |
| C(58,23,3) | 30 | 31 |
| C(70,25,3) | 37 | 38 |
| C(72,23,3) | 51 | 52 |
| C(28,17,4) | 20 | 21 |
| C(40,23,4) | 24 | 25 |
| C(85,13,2) | 53 | 54 |
| C(99,16,2) | 48 | 49 |
| C(77,13,2) | 43 | 44 |
| C(35,10,3) | 76 | 77 |
| C(22,15,6) | 45 | 46 |
| C(24,17,6) | 31 | 32 |
| C(24,17,7) | 56 | 58 |
| C(24,17,8) | 112 | 113 |
| C(36,6,2) | 46 | 47 |
| C(23,17,8) | 59 | 60 |

For the first 30 rows (C(41,9,2) to C(40,23,4)), "previous best" is the value in the La Jolla Covering Repository's final data (Daniel M. Gordon, CC BY 4.0,
doi:10.5281/zenodo.19735294). Fifteen of the previous values came from general constructions. Thirteen came from
computer searches: C(41,9,2) by Colin Barker, C(70,21,2), C(94,14,2), C(96,22,2), C(47,21,3) and C(28,17,4) by Jan de
Heer and Steve Muir, C(41,17,3), C(49,13,3), C(70,25,3), C(72,23,3) and C(40,23,4) by Franco Atzeni in 2024,
C(99,17,2) by Franco Atzeni in 2025, and C(58,23,3) by Giovanni Acerbi with his Wheeling Systems Checker in 2023. For
the other two, C(69,11,2) by Flavio Perona (2015) and C(36,10,3) by Marco Meoli (2019), the repository records no
method.

C(52,11,2) = 29 and C(94,14,2) = 54 meet the known lower bounds, so both are optimal.

On 25 October 2026, 25 of these first 30 coverings were uploaded to coveringrepository.com, which tracks improvements made
after the La Jolla repository froze, as Arhan Canli (Quantavane), where they are the listed records and free to
download. The other five had been reached independently and uploaded there shortly before: C(47,21,3) by Hossein
Farahani on 22 October, C(71,16,2) and C(76,14,2) by Hossein Farahani on 23 October, and C(66,12,2) and C(75,17,2) by
Franco Atzeni on 24 October.

The last 10 rows were added later. For each of them, "previous best" is the value the Covering Repository listed when
we uploaded it there, and each was accepted by its Validator and is listed there at our value. C(85,13,2) and
C(99,16,2) were uploaded on 4 November 2026 and came from the engine's native covering search (see the 4 November
section below). C(77,13,2), C(35,10,3), C(22,15,6), C(24,17,6), C(24,17,7), C(24,17,8), C(36,6,2) and C(23,17,8) were
uploaded on 5 November 2026.

## (v,k,t,m) coverings

A (v,k,t,m) covering, with m > t, asks less: every set of m points must share at least t points with some block.
The Covering Repository (coveringrepository.com) keeps a table of these too. Each of these uses one block fewer than
the value it listed when we uploaded it there (25 and 26 October 2026):

| Entry | Blocks | Previous best |
|---|---|---|
| C(25,9,8,19) | 10 | 11 |
| C(35,12,7,18) | 7 | 8 |
| C(25,15,13,20) | 7 | 8 |
| C(27,15,3,4) | 5 | 6 |
| C(39,13,3,5) | 12 | 13 |
| C(42,15,3,6) | 6 | 7 |
| C(57,15,3,8) | 7 | 8 |
| C(22,13,5,6) | 16 | 17 |
| C(22,9,8,16) | 16 | 17 |
| C(25,10,3,5) | 7 | 8 |
| C(33,11,3,5) | 12 | 13 |

C(25,9,8,19), C(25,15,13,20), C(27,15,3,4), C(39,13,3,5), C(22,13,5,6) and C(22,9,8,16) came from a bit-parallel local search. The other three
are unions with one block holding the first k points: C(35,12,7,18) adds a (23,12,7,12) covering with 6 blocks that
the same search found, C(42,15,3,6) adds our C(27,15,3,4), and C(57,15,3,8) adds our C(42,15,3,6).
Taking complements of the blocks turns a (22,13,5,6) covering into a (22,9,8,16) covering with the same number of
blocks, and our C(25,10,3,5) is the complement of our C(25,15,13,20).

### Uploaded 31 October 2026

Each of these is below the value the Covering Repository listed for it on 31 October 2026 (checked on the live site
that day, before and after the upload):

| Entry | Blocks | Previous best |
|---|---|---|
| C(37,8,2,3) | 15 | 16 |
| C(35,14,3,5) | 7 | 8 |
| C(49,14,3,7) | 8 | 9 |
| C(53,14,3,7) | 11 | 12 |
| C(67,14,3,9) | 12 | 13 |
| C(17,7,4,6) | 17 | 18 |
| C(25,11,5,9) | 7 | 9 |
| C(47,11,5,16) | 14 | 15 |
| C(50,11,5,17) | 14 | 16 |
| C(23,11,6,10) | 9 | 11 |
| C(27,11,6,12) | 9 | 10 |
| C(34,11,6,15) | 10 | 11 |
| C(38,11,6,16) | 15 | 17 |
| C(40,11,6,17) | 15 | 16 |
| C(41,11,6,17) | 18 | 19 |
| C(42,11,6,18) | 14 | 15 |
| C(46,11,6,19) | 18 | 21 |
| C(29,13,7,14) | 5 | 6 |
| C(31,14,7,14) | 5 | 6 |
| C(33,15,7,14) | 5 | 6 |
| C(17,10,8,11) | 17 | 18 |
| C(23,12,8,13) | 9 | 11 |
| C(31,10,8,19) | 37 | 38 |
| C(31,14,8,16) | 5 | 6 |
| C(33,15,8,16) | 5 | 6 |
| C(28,11,9,20) | 10 | 11 |
| C(25,14,10,16) | 7 | 9 |

12 came from the same bit-parallel local search, some run on a growing list of m-subsets: C(37,8,2,3), C(35,14,3,5), C(17,7,4,6), C(23,11,6,10), C(27,11,6,12), C(29,13,7,14), C(31,14,7,14), C(33,15,7,14), C(31,14,8,16), C(33,15,8,16), C(28,11,9,20) and C(25,14,10,16).
3 are their complements: C(25,11,5,9) from C(25,14,10,16), C(17,10,8,11) from C(17,7,4,6) and C(23,12,8,13) from C(23,11,6,10).
The other 12 are unions of two coverings on disjoint point sets (at least one of them ours, the other from the
repository or a single block): C(49,14,3,7) = C(14,14,3,3) + C(35,14,3,5), C(53,14,3,7) = C(18,14,3,3) + C(35,14,3,5), C(67,14,3,9) = C(32,14,3,5) + C(35,14,3,5), C(47,11,5,16) = C(22,11,5,8) + C(25,11,5,9), C(50,11,5,17) = C(25,11,5,9) + C(25,11,5,9), C(34,11,6,15) = C(11,11,6,6) + C(23,11,6,10), C(38,11,6,16) = C(15,11,6,7) + C(23,11,6,10), C(40,11,6,17) = C(17,11,6,8) + C(23,11,6,10), C(41,11,6,17) = C(18,11,6,8) + C(23,11,6,10), C(42,11,6,18) = C(19,11,6,9) + C(23,11,6,10), C(46,11,6,19) = C(23,11,6,10) + C(23,11,6,10) and C(31,10,8,19) = C(14,10,8,9) + C(17,10,8,11).

### Uploaded 1 November 2026

Each of these is below the value the Covering Repository listed for it on 1 November 2026; all 11 were accepted
as new records by the Validator and appear on the site's latest improvements, credited to Arhan Canli (Quantavane):

| Entry | Blocks | Previous best |
|---|---|---|
| C(66,11,2,3) | 24 | 25 |
| C(68,13,2,3) | 19 | 20 |
| C(70,13,2,3) | 20 | 21 |
| C(71,14,2,3) | 18 | 19 |
| C(75,13,2,3) | 23 | 24 |
| C(77,13,2,3) | 24 | 25 |
| C(79,13,2,3) | 25 | 26 |
| C(81,13,2,3) | 26 | 27 |
| C(81,14,2,3) | 23 | 24 |
| C(83,13,2,3) | 27 | 28 |
| C(83,14,2,3) | 24 | 25 |

All 11 came from a direct search over all m-subsets (engine/native/lotto_bits.c).

### Uploaded 4 November 2026

Each of these is below the value the Covering Repository listed for it on 4 November 2026 (08:52 export); all 27 were accepted as new records by the Validator and are listed at these values in the 09:55 export:

| Entry | Blocks | Previous best |
|---|---|---|
| C(21,13,12,17) | 16 | 17 |
| C(21,15,10,12) | 16 | 17 |
| C(21,6,4,9) | 16 | 17 |
| C(21,8,3,4) | 16 | 17 |
| C(22,15,10,13) | 9 | 10 |
| C(22,7,4,9) | 9 | 10 |
| C(29,7,4,12) | 10 | 11 |
| C(33,7,4,13) | 14 | 15 |
| C(35,7,4,13) | 19 | 20 |
| C(36,7,4,15) | 11 | 12 |
| C(37,7,4,14) | 18 | 19 |
| C(40,7,4,16) | 15 | 16 |
| C(42,6,4,17) | 32 | 33 |
| C(43,7,4,18) | 12 | 13 |
| C(44,7,4,17) | 18 | 19 |
| C(45,7,2,3) | 28 | 29 |
| C(47,7,2,3) | 30 | 31 |
| C(47,8,3,8) | 29 | 30 |
| C(56,13,2,3) | 13 | 14 |
| C(57,10,2,3) | 22 | 23 |
| C(58,11,2,3) | 19 | 20 |
| C(75,13,2,4) | 16 | 17 |
| C(80,11,2,3) | 34 | 35 |
| C(81,11,2,3) | 35 | 36 |
| C(82,13,2,4) | 19 | 20 |
| C(83,11,2,4) | 26 | 27 |
| C(85,13,2,4) | 20 | 21 |
| C(58,10,2,3) | 23 | 24 |

Of these and the two (v,k,t) coverings C(85,13,2) and C(99,16,2) above, 10 came from a direct search over all m-subsets (engine/native/lotto_bits.c), 14 are unions of two coverings on disjoint point sets (at least one of them ours, the other from the repository or a single block), 3 are complements of our coverings, and the two (v,k,t) coverings came from the engine's native covering search.

### Uploaded 5 November 2026

Each of these is below the value the Covering Repository listed for it on 5 November 2026; all were accepted as new records by the Validator and are listed at these values:

| Entry | Blocks | Previous best |
|---|---|---|
| C(77,11,2,3) | 32 | 33 |
| C(22,7,7,16) | 45 | 46 |
| C(24,7,7,16) | 112 | 113 |
| C(24,7,7,17) | 56 | 58 |
| C(24,7,7,18) | 31 | 32 |
| C(26,6,6,17) | 59 | 60 |
| C(26,7,7,17) | 127 | 132 |
| C(67,6,2,3) | 77 | 78 |
| C(23,6,6,15) | 59 | 60 |

### Uploaded 6 November 2026

Each of these is below the value the Covering Repository listed for it on 6 November 2026; all were accepted as new records by the Validator and are listed at these values:

| Entry | Blocks | Previous best |
|---|---|---|
| C(18,9,5,6) | 34 | 35 |
| C(18,9,8,12) | 34 | 35 |
| C(30,9,5,10) | 46 | 47 |
| C(30,9,8,20) | 45 | 46 |
| C(33,9,5,11) | 48 | 49 |
| C(34,9,5,11) | 55 | 56 |
| C(36,9,5,11) | 68 | 70 |
| C(44,13,3,5) | 17 | 18 |
| C(62,7,2,4) | 35 | 36 |
| C(84,7,2,5) | 48 | 49 |

### Uploaded 7 November 2026

Each of these is below the value the Covering Repository listed for it on 7 November 2026; all were accepted as new records by the Validator and are listed at these values:

| Entry | Blocks | Previous best |
|---|---|---|
| C(29,8,3,5) | 22 | 23 |
| C(45,8,3,7) | 36 | 37 |
| C(55,8,3,9) | 35 | 36 |
| C(61,8,3,9) | 50 | 51 |

### Uploaded 8 November 2026

Each of these is below the value the Covering Repository listed for it on 8 November 2026; all were accepted as new records by the Validator and are listed at these values:

| Entry | Blocks | Previous best |
|---|---|---|
| C(80,14,2,3) | 22 | 23 |

Other results: [sha389-63587/](sha389-63587/README.md) holds the evidence that Sha(389a1)[p] = 0 for every prime p <= 63,587 and every supersingular prime p < 100,000 (released 18 December 2026, supersedes sha389-54581; computer-assisted, internal referee, not peer reviewed).

Other results: [sha389-54581/](sha389-54581/README.md) holds the evidence that Sha(389a1)[p] = 0 for every prime p <= 54,581 and every supersingular prime p < 100,000 (released 18 December 2026, computer-assisted, internal referees, not peer reviewed).

[pnp-ma-bpts-golden/](pnp-ma-bpts-golden/README.md) holds the note, certificates and programs for: for every c below the golden ratio (1+sqrt5)/2, linear-time Merlin-Arthur (E.BPTIME[n], hence MATIME[n] and QCMATIME[n]) is not contained in BPTS[n^c], randomized time n^c with space n^{o(1)}; this improves 1.4656 (MA) and 1.5 (QCMA) of Mudigonda and Williams (ITCS 2021), whose framework it uses (released 18 December 2026, computer-assisted, internal referees, not peer reviewed; a restricted-model time-space lower bound, not a statement about P vs NP).

New on 18 December 2026 (each folder: statement, programs, certificates, the internal referee's own checks; checked by two
independent programs and an internal referee, not peer reviewed):
[es-half-hexagon-20261218/](es-half-hexagon-20261218/README.md) (Erdos-Szekeres: HALF(6) up to 12 points; a 16-point set
refutes the fixed-direction cup-cap partition; the 1960 construction splits for every n),
[uc-split-counterexample-20261218/](uc-split-counterexample-20261218/README.md) (union-closed sets: a 9-point family breaks the
split induction for an entropy form of Frankl's conjecture),
[ramsey-local-product-barrier-20261218/](ramsey-local-product-barrier-20261218/README.md) (a barrier lemma for every local
2-ary product rule of Ramsey colourings),
[hadamard-cyclotomic-rowsum-20261218/](hadamard-cyclotomic-rowsum-20261218/README.md) (a row-sum bound for cyclotomic
Goethals-Seidel quadruples and 26 checked matrices).

New on 19 December 2026 (hand proofs plus certificates, internal referee with its own programs, not peer reviewed):
[ramsey-product-rule-barrier-20261219/](ramsey-product-rule-barrier-20261219/README.md) (the 144 surviving 4-state product
rules are one rule, PHI; iterating it gives base -> 1 for 49/64 of fine rules under squaring and 3/4 under a fixed seed;
exactly 16 of the 2^26 3-ary rules on the pentagon avoid a monochromatic K7, all one orbit, by three programs),
[base-sequence-yang-dichotomy-20261219/](base-sequence-yang-dichotomy-20261219/README.md) (Yang's x3 multiplication needs
base-sequence input and never gives base-sequence output, so it cannot be iterated; 0 survivors among 9.7 and 42.9 billion
slot-concatenation rules).
[kakeya-sl2-quadric-20261219/](kakeya-sl2-quadric-20261219/README.md) (tubes along lines lying inside SL2(R) in R^4
satisfy an L^2 bound with only a log^3 loss; Kakeya sets in SL2(F_q) have at least q(q+1)(2q+1)/6 points, exact minima 6 for
q = 2 and 19 for q = 3; Kakeya sets of SL2(R) of measure zero exist. That such Kakeya sets have dimension 3 follows from
Wang-Zahl, arXiv:2502.17655, Theorem 1.2, via the projection (x2, x3, x4), and is credited to them; plus the KK-14 follow-up:
the thick-grain sharpness bound and the F_3^4 foliated minimum 24).
[bsd-389a1-padic-regulator-2e8-20261219/](bsd-389a1-padic-regulator-2e8-20261219/README.md) (computer-assisted, two programs plus
the internal referee's third, not peer reviewed: for every good ordinary non-anomalous prime 5 <= p < 2*10^8, p != 389, the
normalised p-adic regulator Reg_p/p^2 of the rank-2 curve 389a1 is a p-adic unit, except p = 16,231 (Stein-Wuthrich 2013) and
p = 32,667,367 (new); for these p, Sha(389a1)[p^oo] is finite iff ord_T L_p = 2).
[hadamard-2t-p-linear-bound-20261219/](hadamard-2t-p-linear-bound-20261219/README.md) (computer-assisted, two programs plus
the internal referee's third, not peer reviewed: for every odd p there is a Hadamard matrix of order 2^t p with
t <= 0.01 log2 p + 4.396e27, and likewise t <= 0.05 log2 p + 81,791 and t <= 0.001 log2 p + 3.159e296; an explicit form of
Krenn-Suppakitpaisarn-Wagner's O(log p / log log p), from Golay lengths 2^a 10^b 26^c and exact lattice-reduction certificates).

## Check them yourself

```sh
python3 verify.py C_41_9_2_27.txt C_17_7_4_6_17.txt   # only the files named: a fraction of a second here
python3 verify.py                                     # every covering: about 20 minutes of CPU on a laptop
```

The script uses only the Python standard library. For each file it checks the block count, that every block has k
distinct points from 1 to v, and that every one of the C(v,t) t-subsets is covered. For a (v,k,t,m) covering it
searches exactly for an m-subset that meets every block in fewer than t points and confirms there is none. Each covering was also checked by
two other independent checkers before release.

## How they were found

A compiled local search in the style of Nurmela and Östergård (1993). With the number of blocks fixed, it minimises the
number of uncovered t-subsets by swapping one point of a block at a time. It alternates simulated annealing with
breakout weighting, the clause-weighting idea from SAT local search. It ran on a laptop at no cost, starting from
random blocks. The engine is open source: https://github.com/arhancanli/quantavane

## Files

- `coverings/C_v_k_t_b.txt` and `coverings/C_v_k_t_m_b.txt`: one block per line, points numbered from 1.
- `records.json`: the table above in machine-readable form.
- `verify.py`: the checker.

## How to cite

Cite this repository for the coverings, and the Covering Repository (coveringrepository.com), the table that
lists them. For one covering, give its entry as well, for example C(41,9,2) ≤ 27.

```bibtex
@misc{quantavane-covering-records,
  author       = {Canli, Arhan},
  title        = {Covering design records from Quantavane},
  year         = {2026},
  howpublished = {\url{https://github.com/arhancanli/quantavane-covering-records}},
  note         = {Quantavane; CC BY 4.0}
}
```

[CITATION.cff](CITATION.cff) gives the same reference for GitHub's "Cite this repository" button.

Known uses of this work are listed in [USED_BY.md](USED_BY.md). If you use it, please open an issue or a pull request
with a link so that yours can be added.

## Licence

CC BY 4.0 (see `LICENSE`). Please credit "Arhan Canli, Quantavane" when you use these coverings.

Arhan Canli, Quantavane · quantavane.com
