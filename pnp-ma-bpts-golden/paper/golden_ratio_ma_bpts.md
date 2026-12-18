# Merlin-Arthur linear time versus randomized small-space machines: the golden ratio

DRAFT, 18 December 2026. Not peer reviewed. Internal checks: one adversarial referee (ACCEPT WITH FIXES) and one second
independent check (PUBLISH); the two reports are internal and not published.
AI-assisted: the proof search, the certificates and the first write-up were produced with AI assistance and checked by
independent programs and internal referees; the author is responsible for every statement.

## Abstract
Mudigonda and Williams (ITCS 2021, arXiv 2012.00330) showed that MATIME[n] is not contained in BPTS[n^c] for c < 1.4656
(the real root of x^3 - x^2 - 1) and QCMATIME[n] is not contained in BPTS[n^c] for c < 1.5, where BPTS[n^c] is randomized
two-sided-error time n^{c+o(1)} with space n^{o(1)}. Using only their rules, we raise both exponents to the golden ratio:
for every c < phi = (1+sqrt5)/2, the class E.BPTIME[n] (hence MATIME[n] and QCMATIME[n]) is not in BPTS[n^c]. The new
ingredient is a round lemma: under the persistent Merlin block, one classical speedup-slowdown round contracts the verifier
exponent by a factor tending to c(c-1), which is below 1 exactly when c < phi.

## 1. Setting (all from MW)
Notation of MW Sec. 2: alternating classes (Q_1 n^{a_1})^{b_1} ... (Q_k n^{a_k})^{b_k} TS[n^t] or BPTS[n^t] (Def 2.5), exponents
hide n^{o(1)} factors; by MW Lemma 2.17 we write one exponent per block. E.BPTIME[n] is MW Def 2.22: a BPTIME[n] verifier that
is bounded-error on every pair (x, w); E.BPTIME[n] is contained in MATIME[n], which is contained in QCMATIME[n].
Assumption H: E.BPTIME[n] is contained in BPTS[n^c]. Rules (MW): Cor 2.8 (deterministic speedup), Cor 2.11 (randomized speedup,
Diehl-van Melkebeek via Nisan and Sipser-Gacs-Lautemann; its first quantifier is absorbed into a preceding block of the same
type, MW footnote 6), Lemma 5.1 (slowdown under H: removing the last block costs c max(t, b_k, a_k, b_{k-1})), and
Lemma 5.2 (a chain from S(eps, x) = (E n^eps)^1 (A n^x)^{max(x,1)} (E x log n)^1 TS[n^{d-x}] to BPTS[n^{d'}] with d' < d
contradicts H).

## 2. The round lemma
Lemma R. Assume H with 1 < c. Fix j >= 1 and let S_j = sum_{i=1}^{j} c^{1-i} + c^{1-j}. For T large enough,
(E n^eps)^1 BPTS[n^T] is contained in (E n^eps)^1 BPTS[n^{rho_j T}], rho_j = c^2 / S_j.
Proof. Put x_1 = T/S_j and x_i = x_1 c^{1-i} (i = 2..j); T large makes every x_i >= 1.
(i) Cor 2.11 with x_1, choosing the E-first form of SGL so that its n^{o(1)}-bit quantifier joins the E n^eps block:
(E n^eps)^1 (A n^{x_1})^{x_1} (E x_1 log n)^1 TS[n^{T-x_1}].
(ii) Cor 2.8 with x_2, ..., x_j (each merges into the last log block):
(E n^eps)^1 (A n^{x_1})^{x_1} (E n^{x_2})^{x_2} ... (Q n^{x_j})^{x_j} (notQ x_j log n)^1 TS[n^{x_j}],
since T - x_1 - ... - x_j = x_j by the choice of S_j; each x_i is below the current verifier exponent.
(iii) Lemma 5.1, j+1 times: the log block costs c max(x_j, 1, x_j) = c x_j; block i >= 2 costs c max(c x_i, x_i, x_{i-1}) = c x_{i-1}
because c x_i = x_{i-1}; block 1 costs c max(c x_1, x_1, 1) = c^2 x_1. Result (E n^eps)^1 BPTS[n^{c^2 x_1}] = (E n^eps)^1 BPTS[n^{rho_j T}].
Each verifier fed to Cor 2.11 comes out of Lemma 5.1, i.e. out of H, so it is bounded-error on every input; the Merlin block
grows by n^{o(1)} bits per round and keeps b = 1. QED.
As j grows, S_j -> c/(c-1), so rho_j decreases to c(c-1), which is < 1 iff c^2 - c - 1 < 0 iff c < phi. At c = phi every
rho_j > 1, so phi is exactly the threshold of this family. (Whether phi is optimal for MW's BPTS rules is open.)

## 3. Theorem and proof
Theorem. For every c < phi, E.BPTIME[n] is not contained in BPTS[n^c]. Hence MATIME[n] and QCMATIME[n] are not in BPTS[n^c].
Proof. Assume H with 1 < c < phi (for c <= 1 use any larger c). Fix j with rho_j < 1, then m with c^3 rho_j^m / 2 < 1, then d large.
Start at S(eps, d/2). Two slowdowns: removing (E log n) gives c d/2; removing (A n^{d/2}) gives c max(c d/2, d/2, 1) = c^2 d/2.
So S is in (E n^eps)^1 BPTS[n^{T_0}], T_0 = c^2 d/2. Lemma R m times: T_m = rho_j^m T_0. Removing the E block: BPTS[n^{c T_m}],
and d' = c T_m = (c^3 rho_j^m / 2) d < d. By Lemma 5.2 this contradicts H. QED.
Comparison: MW Thm 5.3 uses one round 1^k 0^{k+2} that also removes the Merlin block, ratio c^2(c-1) (threshold 1.4656);
MW Thm 5.4 already repeats rounds under the kept Merlin block (arXiv 2012.00330v2, proof of Thm 5.4), with Grover rounds of
ratio 2c/3 (threshold 1.5). The present proof is MW's Thm 5.4 repetition applied to MW's Thm 5.3 classical rounds. Classical
rounds beat Grover rounds exactly when c < 5/3, which is why the QCMA exponent moves as well.

## 4. Lemma 5.2 and the space point
MW's proof of Lemma 5.2 is a sketch. A diagonalizer with one fixed n^{o(1)} space bound cannot simulate every n^{o(1)}-space
machine (MW footnote 7), and E.BPTIME has no known complete problem that would fix the space. The repair: let the start class
use space n^delta in its stages and verifier. The chain above touches the start class only by slowdowns, which apply H to
E.BPTIME languages where space plays no role, so every exponent is unchanged; the diagonalizer then has space n^delta, above
any n^{o(1)} bound for long enough padding, just as MW's n^eps Merlin block covers the n^{o(1)}-bit first quantifier. With
x' = d'/2 the hierarchy step needs x' < d/2 and d'/2 < d/2, both true.

## 5. Certificates and programs
Exact certificates (rational arithmetic) for c = 3/2, 8/5, 161/100; for c = 8/5: j = 10, rho_10 = 0.963505, m = 20, d = 10^6,
eps = 1/1000, 423 steps, smallest speedup parameter 3459.2, d'/d = 0.973669. Checked by two independently written replayers of
MW's rules (lane checker and referee checker) with four red certificates that must fail and do (c = 1.62, too few rounds,
a tampered parameter, deterministic rules). Two independent LP searches (Williams-style) agree on 13 annotations and
reproduce sqrt2 (Lipton-Viglas) and MW's 1.4656; the round family rises to 1.60186 at 584 steps and never exceeds phi.
Files in this folder: certs/*.json, code/{check_cert.py, gen_cert.py, atpA.py, atpB.py, fam.py},
referee/ref_check.py. Re-run: `python -I check_cert.py ../certs/*.json`;
`python -I gen_cert.py 8/5 10 20 1000000 out.json`; `python -I atpA.py one bpts <annotation>`.

## 6. Related work
Diehl and van Melkebeek (randomized time-space lower bounds for the polynomial hierarchy); Diehl (with [DvM06], MATIME[n] not in BPTS[n^c] for c < sqrt2, the bound MW improved);
Mudigonda and Williams (1.4656 and 1.5, the framework used here); Williams (alternation-trading proofs, LP search);
Buss and Williams (limits for deterministic rules). Williams and Xi (ECCC TR26-378, 18 Dec 2026) prove
MATIME[n] not in DTISP[n^{2+delta}, n^delta] for deterministic machines; for randomized small-space machines we know of no
bound above MW's before this note. The golden ratio appeared earlier as the Fortnow-van Melkebeek exponent for NTIME versus
deterministic small space; here it arises from a different recurrence.

## Credit
The framework, all rules and the contradiction lemma are Mudigonda and Williams'. Our contribution is the round lemma and its
combination with their repetition device.
