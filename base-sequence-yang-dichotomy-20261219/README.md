# Base sequences and Yang's x3 multiplication: it needs base-sequence input and never gives base-sequence output

Released 19 December 2026. Hand proofs plus exhaustive program checks, an internal referee with its own programs; not peer
reviewed. No new base sequence and no new Hadamard order is claimed. This is a barrier for one route to the base-sequence
conjecture (BS(n+1, n) for every n).

## Background
Base sequences BS(n+1, n) are four +-1 sequences of lengths n+1, n+1, n, n whose aperiodic autocorrelations sum to zero at
every nonzero shift. Turyn's map sends BS(n+1, n) to T-sequences TS(2n+1) and on to Hadamard matrices of order 4(2n+1).
Wang and Zhu (arXiv:2506.20296, v3 5 Feb 2026) construct BS(n+1, n) for every n <= 43 (BS(42,41), BS(43,42), BS(44,43) for
the first time), so the first open length is n = 44, BS(45, 44) (T-sequence length 89). Earlier: n <= 38 (Djokovic,
arXiv:1003.1454) and BS(40, 39) (Djokovic, arXiv:1008.2043). We re-verified their Table 1 sequences with two programs.

A way to all n would be a lossless multiplication: from BS of length n, a BS of length 3n + 1 or similar. Yang's x3
multiplication (C. H. Yang; see Seberry and Yamada, "Hadamard matrices, sequences and block designs", 1992) takes T-sequences of
length t to T-sequences of length 3t. We asked whether it, or anything in its family, can be iterated on base sequences.

## The family
For T-sequences (P, Q, R, S) of length t (as polynomials, T~(z) = T(1/z) the reflection) and integers c, b, put
X = P + R + z^c Q~,  Y = Q + S - z^c P~,  Z = z^b (P - R) + z^(c+b) S~,  W = z^b (Q - S) - z^(c+b) R~.
Yang's rule is one member.

**Identity Y3 (Yang's identity; KNOWN, restated with proof, not ours).** For all real P, Q, R, S and all c, b, on |z| = 1:
|X|^2 + |Y|^2 + |Z|^2 + |W|^2 = 3 (|P|^2 + |Q|^2 + |R|^2 + |S|^2).

**Lemma YS (T-sequence output forces base-sequence input).** Let (P, Q, R, S) be a TS(t), U = supp P u supp Q and
V = supp R u supp S both nonempty. Then (X, Y, Z, W) is a TS(3t) iff |b| = t and U is an initial or final interval of [0, t),
that is, the input is the Turyn image of a base sequence; c is then fixed by U.

**Lemma YB (never base-sequence output).** For every c, b and every TS(t) input with U, V nonempty, (X+Y, X-Y, Z+W, Z-W) is
never a base-sequence quadruple. (Proof: c - U and c - V partition an interval of length t, and each would have to sit
directly next to [0, t) on the same side.)

**Consequence.** The x3 identity holds for every quadruple, but its geometry is one-way: base-sequence-shaped input is needed
to get a T-sequence out (YS), and a base sequence never comes out (YB). Iterating Yang x3 stops after one step, at
T-sequences. Any lossless BS x 3 has to leave this reflection family.

## Computer negatives (about the stated grammars only)
- N1, slot concatenation: every x3 rule BS(m+1, m) -> BS(u', v') with u' + v' = 3(2m+1) whose output pairs are concatenations of
  six slots (three of length m+1, three of length m), every split and slot order, 32 contents per slot (halves or full input
  sequences, signs, reversals). Program 1 (`factory3.py`, exact meet in the middle, split UUV|UVV, m = 3..6):
  9,663,676,416 generated, 0 survivors; positive control y = 1: 256 of 1024 survive (the identity rules). Program 2
  (`factory_gen.py`, hash and sort, all 7 splits, m = 3, 4, 5): 42,949,672,960 generated, 0 survivors. So no lossless
  slot-concatenation BS x 3 exists.
- N2, Yang skeleton with free signs, block orientations and any block-3 map (`factory_ts.py`): 20,971,520 templates. On
  Turyn (base-sequence shaped) inputs 128 survive, Yang's own rule among them; on general T-sequence inputs 0 survive.
  Agrees with YS.

## Data: raw counts of BS(n+1, n) (ordered quadruples, no equivalences)
n = 1..8: 32, 128, 256, 1792, 3200, 4736, 35584, 35840. n = 1..7 by `bank.py`; n = 3..8 by the referee's independent
meet-in-the-middle enumeration (`referee/ref_lemmaP.py`); they agree on n = 3..7. Data, not a record.
Remark (observation, plausibly folklore): B is never a dihedral image of A in a BS(n+1, n), and agreement on the interior
forces a normal or near-normal sequence; with Wang and Zhu's exhaustive NS(44)/NNS(44) searches this rules out those
shapes at n = 44. Checked by brute force for n = 3..8 (`referee/lemmaP.log`).

## What is new and what is known
Known: base sequences and Turyn's map; Yang's multiplication and identity Y3; the frontier n <= 43 (Wang and Zhu, building on
Djokovic); NS(n) do not exist for n = 41..45 and n = 8k - 2 (so for 41..46), and NNS(42), NNS(44) do not exist (Wang and
Zhu). New here, as far as we found: YS and YB (the one-way geometry of the reflection family) and the two computer
negatives N1, N2. They are small barrier lemmas.

## Files
- `code/yang_lemmas.py`: Y3 on random quadruples, YS and YB by brute force for t <= 9 (`run/yang_lemmas.log`).
- `code/factory3.py`, `code/factory_gen.py`, `code/factory_ts.py`: N1 (two programs) and N2; logs in `code/run/`,
  survivor files in `code/out/`.
- `code/bank.py` (BS banks in `code/bank/`), `code/verify_bs.py` and `code/verify2.py` (two checkers: direct autocorrelation
  sums; integer convolution plus FFT); `code/out/wz_frontier.txt` (Wang-Zhu Table 1, re-verified). `code/parse_wz.py` extracts
  that table from the arXiv text, which is not included: save it as `lit/2506.20296v3.txt` to re-run it.
- `referee/`: the referee's own programs: `ref_yang.py` (Yang x3 on BS(3,2)..BS(6,5), Y3 random check), `ref_ysyb.py`
  (YS/YB brute force t = 2..7), `ref_lemmaP.py` (all BS(n+1, n), n = 3..8), with logs.

## How to re-run (Python 3 with numpy)
```sh
cd code
python3 -I bank.py 7 && cat bank/bs_*.txt > bank/all.txt && python3 -I verify_bs.py bank/all.txt && python3 -I verify2.py bank/all.txt
python3 -I verify_bs.py out/wz_frontier.txt && python3 -I verify2.py out/wz_frontier.txt    # ok=3 bad=0 twice
python3 -I yang_lemmas.py                       # YS brute: cases=6700800 TS-outputs=144 ... ; YB brute: BS-outputs=0
python3 -I factory3.py 1 3,4,5 2                # positive control: survivors=256
python3 -I factory3.py 3 3,4,5,6 2              # RESULT ... generated=9663676416 survivors=0
python3 -I factory_gen.py 3,4,5 1 0             # RESULT ... generated=42949672960 survivors=0
python3 -I factory_ts.py                        # RESULT ... survivors_turyn=128 survivors_generic=0 (~6 min)
cd ../referee
python3 -I ref_yang.py ; python3 -I ref_ysyb.py ; python3 -I ref_lemmaP.py > lemmaP.log   # ~1 min
```

## Left out
Local-search runs toward n = 44 (no BS(45, 44) found; heuristic), search-cost measurements and the internal referee report.
Nothing in the programs was edited.

AI assistance: the searches, the programs and the first write-up were produced with AI assistance and checked by
independently written programs and an internal referee; the author is responsible for every statement.
