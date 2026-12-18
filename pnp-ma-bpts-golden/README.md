# Linear-time Merlin-Arthur versus randomized small-space machines: every exponent below the golden ratio

Released 18 December 2026. Live page: https://quantavane.com/results/new/ma-vs-bpts-golden-ratio/

## Statement

For every c < (1+sqrt5)/2 = 1.6180..., there are problems solvable by linear-time Merlin-Arthur protocols (the class
E.BPTIME[n] of Mudigonda-Williams, inside MATIME[n] and QCMATIME[n]) that no randomized two-sided-error algorithm solves in
time n^c and space n^{o(1)}. In symbols: E.BPTIME[n], hence MATIME[n] and QCMATIME[n], is not contained in BPTS[n^c].

Previous bounds: c < 1.4656 (the real root of x^3 - x^2 - 1) for MATIME[n] and c < 1.5 for QCMATIME[n]
(Mudigonda-Williams, ITCS 2021).

This is a time-space lower bound for a restricted machine model (randomized machines with n^{o(1)} space). It is not a
statement about P vs NP.

## Credit

Everything here is built on A. S. Mudigonda and R. R. Williams, "Time-Space Lower Bounds for Simulating Proof Systems with
Quantum and Randomized Verifiers", ITCS 2021, arXiv:2012.00330. The framework, all rules (Cor 2.8, Cor 2.11, Lemma 5.1), the
contradiction lemma (Lemma 5.2) and the device of repeating rounds under a kept Merlin block (proof of their Thm 5.4) are
theirs. The new part is one round lemma (Lemma R in the paper): under the Merlin block, one classical speedup-slowdown round
contracts the verifier exponent by a factor tending to c(c-1), which is below 1 exactly when c < phi. MW's proof of
Lemma 5.2 is a sketch; section 4 of the paper writes out how the space bound of the diagonalizer is handled.

AI assistance: the proof search, the certificates and the first write-up were produced with AI assistance and checked by
independently written programs and internal referees; the author is responsible for every statement.

## Files

- `paper/golden_ratio_ma_bpts.md`: the note (statement, round lemma, proof, the Lemma 5.2 space point, related work).
- `certs/`: exact certificates (rational arithmetic) of alternation-trading proofs under MW's rules.
  Valid: `cert_c3_2.json`, `cert_c8_5.json`, `cert_c161_100.json` (the analytic family at c = 3/2, 8/5, 161/100),
  `lp_len21_c149.json`, `lp_len34_c3_2.json` (from the LP search). Red controls that must not give a contradiction:
  `red_c162_100.json` (c = 1.62 > phi), `red_c8_5_m3.json` (too few rounds), `red_tamper_c8_5.json` (one parameter changed),
  `red_detrules_c8_5.json` (the c = 8/5 chain under deterministic rules).
- `code/check_cert.py`: exact replayer of MW's rules (checker 1). `code/gen_cert.py`: generator of the analytic family.
  `code/atpA.py`, `code/atpB.py`: two independently written LP searches (Williams-style); `code/fam.py`, `code/famF.py`,
  `code/lp2cert.py`: family scans and LP-to-certificate conversion.
- `referee/ref_check.py`: an independently written replayer (checker 2, written from MW's paper, not from check_cert.py);
  `referee/mw_template.py`: green test on MW's own 1^k 0^{k+2} chain (reproduces their 1.4656).
- `logs/`, `referee/ref_check.log`, `check2/`: the logs of the runs of 18 December 2026.

## How to re-run

Python 3. `check_cert.py`, `gen_cert.py`, `ref_check.py` and `mw_template.py` use only the standard library; `atpA.py` and
`atpB.py` need numpy and scipy. Run from the folder named (the scripts import their neighbours from `.`).

```sh
cd code
python3 -I check_cert.py ../certs/*.json           # 5 valid certificates OK; reds NOCONTRA or FAIL (compare logs/check_all.log)
python3 -I gen_cert.py 8/5 10 20 1000000 out.json  # rebuilds the c = 8/5 certificate (j = 10, m = 20, d = 10^6)
python3 -I check_cert.py out.json                  # OK, ratio d'/d = 0.973668934, 423 steps
python3 -I atpA.py one bpts 1001111000001111000001111000000   # LP optimum for one annotation (cstar = 1.5032919985)
python3 -I atpB.py ../logs/cmp_list.txt            # program B on the 13 comparison annotations (compare logs/cmpAB.log)
cd ../referee
python3 -I ref_check.py hand 8/5 10 20 1000000 ../certs/cert_c8_5.json   # rebuilds the chain; cert_identical=True
python3 -I ref_check.py replay ../certs/*.json     # compare referee/ref_check.log
python3 -I mw_template.py .                        # MW's template: ratio < 1 at c = 1.465, > 1 at c = 1.466
```

The red certificate `red_detrules_c8_5.json` is a model-flag control for checker 1 (it FAILs there); checker 2 replays only
the randomized (BPTS) rules by design, so it reports the same chain as a contradiction, as its log shows. The other three
reds fail in both checkers. The two LP searches agree on 13 annotations and reproduce sqrt2 (Lipton-Viglas, deterministic)
and MW's 1.4656; along the round family they rise to 1.60186 at 584 steps and never exceed phi.

## Left out

- The internal referee reports (they also discuss internal planning and correspondence) and third-party papers.
- Exploratory search programs and logs not used in the proof.
- Edits for publication: in the paper, the line naming the two internal report files; in `check2/rerunA.sh`, the local
  Python path (now `$PYTHON`, default `python3`); in `referee/ref_check.py`, the internal report's file name in the
  docstring. Nothing else was edited.

## Status

Computer-assisted search and exact certificates, replayed by two independently written checkers; one adversarial internal
referee (accept with fixes, fixes applied) and one independent internal second check. Not checked in Lean (no Lean model of
alternating time-space classes is used here). Not peer reviewed. Whether phi is optimal for MW's rules is open.

Licence: CC BY 4.0 (see the top-level `LICENSE`).
