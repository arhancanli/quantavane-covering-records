# Referee report: claims/2026-12-15-b2-6-sha389-ss-31799.md (Sha(389a1)[31,799^oo] = 0, supersingular)

Fresh adversarial referee, 15 Dec 2026, 23:0x-23:1x +0400. I did not write the claim. Read: the claim, Theorem 2 of
claims/2026-11-25-sha389-certificate.md, its referee report claims/REFEREE_20261125_sha389_cert.md, m2ss/ROUTE_M2SS.md
(sec. 1-3), code/sha389_{A,B}.{py,c}, code/b26_ss_check.py, runs/ss_20261215 logs and outputs. Nothing of theirs edited;
the coordinator run (34,781, 36,263, 45,161) not touched.

**VERDICT: ACCEPT WITH FIXES (fix is non-blocking, documentation only).** Sha(389a1)[31,799^oo] = 0, Tier 5 as stated.
Refereed list becomes: every p < 16,231 plus 28,591, 30,671, 30,869, 31,799. 34,781, 36,263, 45,161 are correctly NOT claimed.

## 1. Theorem 2 at p = 31,799, line by line
- Earlier acceptance: Theorem 2 (route m2ss) was accepted for SUPERSINGULAR p: route referee 22 Nov (p = 107, 599, 1049, 2957),
  and the 25 Nov referee signed it at the supersingular 14,633 and 15,101 (report sec. 2-3). Not ordinary-only.
- H1: 31,799 prime (PARI isprime), >= 5, != 389: good reduction.
- H2: a_p = 0 by my own point count (table of y^2 + y values, independent of the checker's Legendre sum) and PARI ellap.
  For p >= 5, Hasse gives a_p = 0 <=> supersingular, so Pollack's integral L+- exist (I5).
- H3: rhobar_p surjective: irreducible at supersingular p > 2 (Serre 1972 Prop. 12, level-2 fundamental character),
  transvection from the Tate curve at 389 (ord_389 Delta = 1 prime to p), Serre Prop. 15 => contains SL_2(F_p); det onto.
  Correct and p-uniform for p >= 5. (Kato/Kobayashi supersingular divisibility itself is inherited from the 22 Nov route,
  "not re-read" there; unchanged here.)
- H4: j = 2 <= p - 2.
- H5 (saturation at p): the cited m2ss/saturation_389a1.log covers only primes <= 12,000, NOT 50,000 (FIX 1). I ran
  PARI ellsaturation(E, [(-1,1),(0,0)], 50000): returns [(0,0),(1,-1)], and det(height matrix) ratio = 1.000, so index 1
  at every prime <= 50,000. H5 holds. (Also the basis is Cremona's Mordell-Weil basis.)
- H6: c_389 = 1, torsion trivial, c_oo = 2, Manin constant (N squarefree): units at p.
- H7: r0 = first coordinate of Reg_gamma in (omega, F omega), v = 0 in both programs.
- Implication (checked the algebra): in (omega, F omega), phi = [[0,-1],[1/p,0]]; (1-phi)^-2 applied to the T^2 coefficient
  (c+/p, -c-/p) gives first coordinate (-c+ + p(c+ + 2c-))/(1+p)^2 == -c+_2 == T_2 (mod p) (c- in Z_p by Pollack).
  Perrin-Riou: (1-phi)^-2 L_p^* = d(0) * (unit * #Sha[p^oo] * prod c_v * c_oo) * Reg_gamma, a scalar times a vector, so the
  first-coordinate ratio S = T_2/r0 has v_p(S) >= v_p(#Sha[p^oo]); S = 2 a unit => Sha[p^oo] = 0. Also
  2 * 17362 = 34724 == 2925 (mod 31799): S = 2 confirmed by hand.

## 2. Programs and outputs
- Unchanged: sha256 prefixes of sha389_A.py/B.py/A.c/B.c (3938ce36.., 580d7204.., 7147a10c.., 3f0945cf..) equal the files
  at commit 4a5b7da56c (25 Nov, the only commit touching them) and the working tree; run_ss.log records the same.
- Outputs: A and B at 31,799 both T = [0,0,2925,13414], r0 = 17362, v(Reg_gamma) = [0,0], S = 2; the 25 Nov A record is
  identical. Both logs: self-test 0/3000, red 74 / 35, RESULT done; B's PARI stack grew to the 650 MB cap (no error).
- Independence: theta sums genuinely separate (regular vs nearest-integer continued fractions, different table lifts,
  s by recursion vs direct power, different half-ranges); both rely on PARI msfromell/mseval for the table and on PARI's
  p-adic height code (ellpadicregulator vs assembled ellpadicheight + ellpadicfrobenius) for r0. Same limitation the
  25 Nov referee accepted; noted, not blocking.
- My recomputations: (a) r0 at 31,799 in a CHANGED unimodular basis (P1+P2 = (1,0), P2 = (0,0)), precision 3 instead of 4:
  ellpadicregulator gives valuations [0,0], r0 = 17362 (7 s, 338 MB peak RSS, stack cap 5.6e8). (b) A third route for
  the theta coefficients at 107 and 599: direct PARI mseval at every a in (Z/p^2)^x, s(a) from the PARI p-adic log (no
  continued fractions, no q_p formula): T = [0,0,86,47] and [0,0,543,216], equal to A, B and the 22 Nov controls.
  (c) Programs A and B re-run by me at 107 and 599 (scratch dirs): both T and r0 = 43, 571, S = 2, CERT.
- Planted errors in the C kernels: one Manin-symbol table entry +1 at p = 599 gives A T = [118,62,550,574], B T =
  [96,295,185,550] (caught: T0/T1 != 0 and A != B).

## 3. Checker (code/b26_ss_check.py): strict enough
PASS on the live 31,799 (with --prior runs/sha389_20261125 and --red: all five built-in reds OK) and on my 107/599 runs.
My own plants, each FAIL as required: B's r0 + 1; B's T_3 + 1; T_2 = 0 in both; S = 3 in both (recomputed); v_Reg_gamma
[1,0] in both; duplicated record; a --prior record with r0 off by one; records relabelled to the ordinary 601 (a_p = -40).
Limits (not blocking): it cannot recompute r0 (needs PARI); its log regexes take the first match.

## 4. Fixes
FIX 1 (H5): replace "saturated at every prime <= 50,000 (m2ss/saturation_389a1.log ...)" by "<= 12,000 in that log; <= 50,000
by this referee's ellsaturation run (referee/ss31799_20261215/indep1.log)".
Remark: A's ellpadicregulator in the basis ((1,0),(0,0)) needed only 7 s / 338 MB at 31,799; a smaller-height basis may
bring the remaining primes (B at 34,781, 36,263; A and B at 45,161) under 800 MB.

## 5. Re-run (referee/ss31799_20261215/, PY = the cypari2 venv python, run with -I -B)
"$PY" -I -B chk_ss31799_indep.py 3e8   (a_p, S arithmetic, saturation to 50,000, direct-mseval T at 107, 599; ~45 s)
"$PY" -I -B chk_ss31799_reg.py 5.6e8   (index check, r0 at 31,799 in the changed basis; ~7 s)
chk_ss31799_plant.py SRC DST HOW       (my planted copies; then code/b26_ss_check.py DST 599)
