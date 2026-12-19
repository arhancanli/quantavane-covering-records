# The p-adic regulator of 389a1 for every ordinary prime below 2*10^8

Released 19 December 2026. Computer-assisted; two independently written programs plus a third program written by the
internal referee; internal referee, not peer reviewed.

## Statement

Let E = 389a1, the elliptic curve y^2 + y = x^3 + x^2 - 2x of conductor 389 and rank 2, with E(Q) = Z P1 + Z P2,
P1 = (-1, 1), P2 = (0, 0), and P3 = P1 + P2 = (1, 0).

For every prime 5 <= p < 2*10^8, p != 389, of good ordinary non-anomalous reduction, the normalised cyclotomic p-adic regulator
Reg_p(E)/p^2 is a p-adic unit, except for

- p = 16,231 (Stein-Wuthrich 2013: ord_p Reg_p = 3), and
- p = 32,667,367 (new: ord_p Reg_p >= 3).

Hence Schneider's non-degeneracy conjecture holds for E at all these primes except possibly 32,667,367 (whether Reg_p = 0 there
is open).

Method: the first p-adic digit of the Mazur-Stein-Tate height, read off from Fermat quotients of division values mod p^2. Two
independent programs (an elliptic divisibility sequence; a group-law ladder with baby-step giant-step a_p) and an independent
recomputation at 203 primes, checked against PARI's p-adic regulator for p <= 30,011. Two such primes below 2*10^8, against a
heuristic expectation sum 1/p ~ 2.5.

"Good ordinary non-anomalous" means a_p != 0 and a_p != 1 mod p. For these p the mod-p representation of E is surjective (true
for every odd p != 389), so no further prime is excluded. In the range there are 228 supersingular and 77 anomalous primes above
1.026*10^8 (and 667 and 242 below); they are outside the statement.

## What this says about Sha, and nothing more

For these p, Sha(E/Q)[p^oo] is finite if and only if ord_T L_p(E, T) = 2.

That is the whole Sha content. The census by itself proves nothing about the finiteness or the size of any Sha(389a1)[p^oo].
(Reason: Kato's divisibility and Schneider/Perrin-Riou give ord_T char(X) >= 2, with equality iff Sha[p^oo] is finite and
Reg_p != 0; the census supplies Reg_p != 0, and Skinner-Urban give ord_T char(X) = ord_T L_p.)

## Credit and prior art

- p = 16,231 is due to W. Stein and C. Wuthrich, "Algorithms for the arithmetic of elliptic curves using Iwasawa theory",
  Math. Comp. 82 (2013), Section 12: Theorem 12.3 (Sha(389a)[p] = 0 for every good ordinary p < 48,859 except 16,231) and
  Remark 12.4 ("For the prime p = 16,231, we have ord_p(Reg_p) = 3 instead of 2 = rank(E)"). The census below 48,859 is
  theirs; nothing here replaces it. Our programs reproduce their value at 16,231.
- The height normalisation is that of B. Mazur, W. Stein and J. Tate, "Computation of p-adic heights and log convergence",
  Documenta Math. Extra Volume Coates (2006); see also D. Harvey, "Efficient computation of p-adic heights", LMS J. Comput.
  Math. 11 (2008).
- Prior-art search for 32,667,367 and for the range [48,859, 2*10^8] (19 December 2026): no hit in an exact-number search; the
  LMFDB page of 389.a1 lists p-adic regulators only for p <= 97 and Iwasawa invariants only for p <= 47 and p = 389; Stein-
  Wuthrich stop at 48,859; Harvey 2008 has no table for 389a. We did not read Mazur-Stein-Tate 2006 or Balakrishnan's p-adic
  height papers in full for this release. New as far as we checked; corrections welcome.

## D(p) and its relation to Reg_p

For a non-anomalous prime p >= 5 let m = #E(F_p) (a p-unit) and, for a point P of E(Q), let psi_n(P) be the n-th division
value. Define

    h(P) = q_p(-psi_{m-1}(P) psi_{m+1}(P)) / (2 m^2)  in F_p,   q_p(u) = (u^(p-1) - 1)/p mod p (Fermat quotient),
    H12  = (h(P3) - h(P1) - h(P2)) / 2,
    D(p) = h(P1) h(P2) - H12^2  in F_p.

Why: for Q = mP in the formal group, x(Q) = A/d^2 with d = psi_m(P) and A == -psi_{m-1} psi_{m+1} mod p^2, and
sigma(Q)/d = (-A/B)(1 + O(p^2)) (a1 = 0), B^2 == A^3 mod p^2, so (1/p) log_p(sigma(Q)/d(Q)) == q_p(A)/2 mod p. Hence h is the
first p-adic digit of the Mazur-Stein-Tate cyclotomic height, D is the determinant of the height matrix mod p, and (heights lie in
Z_p for non-anomalous p >= 3) Reg_p/p^2 lies in Z_p with

    Reg_p / p^2 == 4 D(p)  (mod p)   in PARI's normalisation (ellpadicregulator).

So D(p) = 0 iff p divides Reg_p/p^2, i.e. ord_p Reg_p >= 3. D does not depend on the multiple m used (checked with 3m) nor,
up to non-zero squares, on the basis.

Check of Reg_p/p^2 == 4D against PARI's ellpadicregulator (which uses the E2 algorithm, not this formula), from
`ref_k57/ref57.log`:

    PADICREG p=1009  v_p(Reg)=2 Reg/p^2 mod p=597   4D=597
    PADICREG p=5003  v_p(Reg)=2 Reg/p^2 mod p=1240  4D=1240
    PADICREG p=10007 v_p(Reg)=2 Reg/p^2 mod p=3803  4D=3803
    PADICREG p=16223 v_p(Reg)=2 Reg/p^2 mod p=12401 4D=12401
    PADICREG p=30011 v_p(Reg)=2 Reg/p^2 mod p=29566 4D=29566
    PADICREG p=16231 v_p(Reg)=3 Reg/p^2 mod p=0     4D=0

At 16,231 PARI gives Reg_p = 1930*p^3 + 2051*p^4 + 6298*p^5 + 11467*p^6 + O(p^7) (`k57/out/reg16231.log`). An earlier check
(by the referee of the 18 December release) matched the formula against PARI at all 120 ordinary non-anomalous p < 700. PARI's
regulator at 32,667,367 needs more than 400 MB of stack and was not computed (`k57/out/reg32667367.log`).

## The programs

| Range | Program 1 | Program 2 / third program |
|---|---|---|
| 5 <= p <= 1.0262*10^8 | `k53/k53_eds.c` via `k53/k53_factory.py` (elliptic divisibility sequence mod p^2, PARI a_p); log `k53/out/census.log`: `D_zeros=[16231,32667367]` | referee's `ref_k53/refD.py` (8-term division-sequence ladder mod p^2); `ref_k53/scan.log` [7, 1.5e6] `D_zeros=[16231]`, `ref_k53/census_1..6.log` [1.5e6, 1.0262e8] `D_zeros=[32667367]` |
| 1.026*10^8 < p < 2*10^8 | `k53/k53_eds.c` via `k56/k56_factory.py`; log `k56/out/factory_2e8.log`: `SUMMARY reached=200000000 ... D_zeros=[16231, 32667367]` | `k57/k57_jac.c` (C, no PARI, no shared code: a_p by baby-step giant-step in the Hasse interval, unique survivor so a_p is certified; psi values by an affine group-law ladder); `k57/out/census_*.txt`, no DZERO line |
| 203 primes | | referee's `ref_k57/ref57.py` (Python big integers, memoised division-value recursion mod p^2, pairing also by the parallelogram law with P1 - P2 = (4, 8)) |

Program 2 on (102,600,000, 200,000,000] (8 chunks): primes 5,176,287 (= the difference of PARI's primepi), ordinary
non-anomalous 5,175,972, supersingular 228, anomalous 77, ambiguous a_p 0, no zero of D. Ten primes were declined by Program 2
(the order of some P_i mod p is tiny, so the ladder hits O; `k57/out/flagged_primes.txt`); they were decided by Program 1 and by
the referee's program: all ten admissible, D != 0 (`ref_k57/flag57.log`: `RESULT REF-K57 flagged n=10 admissible=10 Dzero=0`).
For eight of them Program 2 prints a placeholder in the a column of its FLAG line; their a_p comes from PARI.

Chunk checksums printed by Program 2 (`chk=`), reproduced exactly by an independent re-run of the referee:

    102600000-114775000  8359446989860582696     151300000-163475000  1374928967920661841
    114775000-126950000  12182206523823949253    163475000-175650000  4448041560363646862
    126950000-139125000  185343397949846134      175650000-187825000  1171204331608747619
    139125000-151300000  6243303349861554522     187825000-200000000  13567631633618863166

Agreement: Program 2 equals Program 1 on h(P1), h(P2), h(P3), D at 2,592/2,592 sampled primes of the upper range and at 414/414
primes below 3000. Referee's comparison at 203 primes (200 seeded random primes in (1.0262e8, 2e8] plus 16,223, 16,231,
32,667,367):

    RESULT REF-K57 own-D primes=203 admissible=203 zeros=[16231, 32667367] parallelogram_mismatch=0 multiple3m_mismatch=0
    RESULT REF-K57 cmp primes=203 prog1_disagree(h1,h2,h3,D)=0 prog2_disagree=0 prog2_ap_disagree=0 refD_zeros=['16231', '32667367']

Controls: Program 2 on (16000, 16500] and (32,667,000, 32,668,000] prints `DZERO p=16231 a_p=128` and
`DZERO p=32667367 a_p=6260`; with a planted error (initial psi_2(P2) doubled, `K57_RED=1`) it disagrees at 405 of 415 primes
below 3000 and changes the checksum on (1.5e8, 1.502e8].

File checksums: `SHA256SUMS` (run `shasum -a 256 -c SHA256SUMS`).

## How to re-run

Needs a C compiler, Python 3 and cypari2 (PARI/GP) for Program 1, the referee's programs and the PARI checks; Program 2 needs
only a C compiler. From this folder:

```sh
mkdir -p k53/bin k57/bin
cc -O2 -o k53/bin/k53_eds k53/k53_eds.c
cc -O2 -o k57/bin/k57_jac k57/k57_jac.c
(cd k57 && ./run_census.zsh)                    # Program 2, 8 chunks, about 3 minutes; out/census.log ends "RESULT k57 census done"
(cd k57 && python3 -I cmp_sampleA.py 'out/census_*.txt')   # Program 1 vs Program 2 on 2,592 primes: disagree=0
(cd k57 && python3 -I resolve_flagged.py)       # the 10 declined primes by Programs 1 and B
(cd k57 && python3 -I reg16231.py 16231 5)      # PARI: v_p(Reg_p) = 3 at 16,231
(cd k56 && python3 -I k56_factory.py 200000000 out/fac2e8)   # Program 1 on the upper range (hours, single-threaded)
(cd ref_k53 && ./run_census.zsh)                # referee census on [1.5e6, 1.0262e8]; set PYTHON to a Python with cypari2
(cd ref_k57 && python3 -I ref57.py ref57_rows.txt > ref57.log)   # referee's program and the PARI regulator checks
(cd ref_k57 && cc -O2 -o k57_jac ../k57/k57_jac.c && awk '{print $1}' ref57_rows.txt | ./k57_jac list > prog2_rows.txt \
  && awk '{print $1,$2}' ref57_rows.txt | ../k53/bin/k53_eds > prog1_rows.txt && python3 -I cmp57.py)
(cd ref_k57 && python3 -I flag57.py)
```

Program 1 below 1.0262*10^8: `cd k53 && python3 -I k53_factory.py 102620000 <minutes>` (see its header). Only file paths were
changed in the copies here (the location of the k53_eds binary and of k56_lib); no arithmetic was touched.

`REFEREE_K57_excerpt.md` is the internal referee's report, restricted to the parts about this statement.

## Status

Computer-assisted; two independent programs plus the referee's third; internal referee, not peer reviewed. Not claimed:
anything about Sha(389a1)[p] for p > 63,587, any infinite set of primes, or the value of Reg_p at 32,667,367.
