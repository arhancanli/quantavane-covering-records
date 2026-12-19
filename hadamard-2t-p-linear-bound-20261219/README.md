# Hadamard matrices of order 2^t p: t <= 0.01 log2 p + 4.396e27 for every odd p

Released 19 December 2026. Computer-assisted: an explicit certificate checked by two independent programs and by an
internal referee with a third program of its own; not peer reviewed.

## Setting
For odd p let t(p) be the least t such that a Hadamard matrix of order 2^t p exists, and u = log2 p. Seberry (1976) proved
t(p) <= 2 log2 p + O(1); Craigen (1995) brought the slope to 2/3, Livinskyi (2012) to 3/13, and Du-Jiang (arXiv:2401.15381,
preprint) to 3/20. Krenn-Suppakitpaisarn-Wagner (J. Number Theory 208 (2020), arXiv:1808.06330) showed that every integer
is a sum of O(log n / log log n) numbers of the form b_1^(a_1) ... b_r^(a_r); with Craigen's theorem this gives
t(p) = O(log p / log log p), so every slope c > 0 works for p large enough, but with no explicit threshold or constant.

Input used here (classical): Golay pairs exist for every length 2^a 10^b 26^c (Turyn 1974), and Golay pairs of lengths
l_1, ..., l_k with l_1 + ... + l_k = (p - 1)/2 give a Hadamard matrix of order 2^(2k+2) p (Craigen 1995; Livinskyi 2012,
Thm 3.10). So t(p) <= 2k + 2 whenever (p - 1)/2 is a sum of k elements of S2 = {2^a 10^b 26^c : a, b, c >= 0}.

## Results
**Theorem (explicit linear bounds, every odd p).** For every odd p:
- t(p) <= 0.05 log2 p + 81,791
- t(p) <= 0.01 log2 p + 4.396e27 (program 1 prints 4.395626e27, rounded up)
- t(p) <= 0.001 log2 p + 3.159e296

These are the record lines. The same certificate gives a line t(p) <= c log2 p + D_c for every slope c >= 2/6639.44 = 0.000302
(run `code/c5_rec.py`); it also prints 0.15u + 175, 0.1435u + 191, 0.10u + 477, 0.0934u + 612, which are valid but not records
(at slopes c >= 0.0855 an earlier exact table of ours is better, e.g. 0.10u + 206). The slopes are far below every slope in
print (3/20 is the smallest we know); the price is the additive constant. Our own earlier one-odd-base bound (S1 = {2^a 10^b},
internal, refereed in the lab, not released) was 0.10u + 409,299, 0.05u + 5.9e10 and 0.01u + 2.271e58. Part of the gain
2.271e58 -> 4.396e27 comes from the method: the referee's program, with the same lattice method on S1 alone, gives 0.01u + 7.39e56.

**In-range constants.** For 2^(2^w0) <= p <= 2^(2^3323): t(p) <= C(w0) log2 p / log2 log2 p with
C(16) = 1.6119, C(20) = 1.4344, C(24) = 1.3333, C(32) = 1.2268, C(64) = 1.1009, C(128) = 1.0532, C(256) = 1.0302,
C(1024) = 1.0077, C(2048) = 1.0050, C(3000) = 1.0029. These hold ONLY in that range and are not asymptotic constants. The range
ends because the certificate's top level is beta = 3320 (remainders up to 2^3323.345 bits); that is the depth of the
computation, not a mathematical barrier. The linear bounds above cover every p: beyond the top level each greedy step removes
at least 6,639 bits.

**Method lemma (upper bound).** Let a_1, ..., a_n be odd with Golay pairs at every length 2^a a_1^(b_1) ... a_n^(b_n), and let
omega be the Diophantine exponent of (log2 a_1, ..., log2 a_n) (|h_0 + h . theta| >= c_w H^(-w) for every w > omega). Then for
every eps > 0 and large odd p, t(p) <= (2(omega - n + 1)/n + eps) log2 p / log2 log2 p. Proof: Minkowski's second theorem on the
lattice {(b, b . theta - m)}, the covering-radius bound by half the sum of the successive minima, and the greedy step count.
For n = 1 it gives 2(mu - 1), mu the irrationality measure, matching the Krenn-Suppakitpaisarn-Wagner scheme; omega = n would
give 2/n. It is an upper bound only; the tools are classical and the formula may be folklore.

**Conditional remark (not counted).** Chudnovsky, arXiv:2611.30820 (v1, 23 Nov 2026, unrefereed preprint, ineffective
constants), Corollary 1.2 with the logarithms of 2, 10, 26 gives omega(log2 10, log2 26) <= 3. If that preprint is right, the
lemma with S2 (n = 2) gives t(p) <= (2 + eps) log2 p / log2 log2 p for large p.

## The method in one paragraph
Write (p - 1)/2 greedily as a sum of elements of S2. A term 2^a 10^b 26^c is within a factor 2^(-g) below the remainder r
exactly when the point b log2 10 + c log2 26 (mod 1) lies within g below the fractional part of log2 r. With two odd bases
there are about y^2/31 usable points for a y-bit remainder, so a step can remove about 2 log2 y bits instead of log2 y with one
base. To make this rigorous at each scale T = 2^beta, an exact LLL reduction (python-flint) of
[[2^40, 0, theta Q], [0, 2^40, phi Q], [0, 0, Q]] gives a unimodular basis of {(b, c, b theta + c phi - m)}; from it, every
target has a lattice point with 0 <= b <= Bt, 0 <= c <= Ct and gap at most Et = sum |e_i|. So once the remainder has at least
Y = Bt theta + Ct phi bits, one greedy step removes at least delta = -log2(1 - 2^(-Et)) bits. Summing the step bounds over the
3,901 levels gives k((p - 1)/2), hence t(p) <= 2k + 2.

## Certificate
`cert/cert3320.jsonl.gz` (6.3 MB; 17.7 MB unpacked, 4,085 lines, 3,901 distinct levels, beta = 1 to 3320). One JSON object per
line: `beta` (scale log2 T), `rows` (the 3 x 3 integer basis, rows (b_i, c_i, m_i), as strings, determinant +-1), `Yceil`
(integer, >= the level threshold Y in bits), `log2Y`, `Et_log2` (log2 of the gap, informational), and `delta_num/delta_den`
(the guaranteed drop in bits, an exact rational, rounded down). `cert/cert300.jsonl` is the beta <= 300 part used by the tamper test.

## How to re-run
Python 3 with mpmath and python-flint (`pip install mpmath python-flint`). From this folder:
```sh
gunzip -k cert/cert3320.jsonl.gz
python3 -I code/c5_cov.py 3320 run2.jsonl                      # program 1a: rebuild the certificate (~3 min); compare with cert/cert3320.jsonl
python3 -I code/c5_rec.py cert/cert3320.jsonl                   # program 1b: step bound -> C(w0) and D_c, rounded up (compare run/rec3320.log)
python3 -I code/c5_check2.py cert/cert3320.jsonl                # program 2: interval re-check of every line, brute gaps, exact greedy (~2 min)
python3 -I code/c5_check2_consts.py cert/cert3320.jsonl run/rec3320.log   # program 2b: 214,995 samples vs every printed constant
python3 -I code/c5_check2.py cert/cert300.jsonl red             # tamper test: must print FAIL (compare run/check2_300_red.log)
cd referee && python3 -I ref_c5.py theirs ../cert/cert3320.jsonl         # referee: arb re-derivation of every line + own step bound
python3 -I ref_c5.py own2 3320 own2.jsonl                        # referee: its own certificate from scratch (~1 min)
```
Logs: `run/` (programs 1 and 2, tamper tests), `referee/` (theirs.log, own2.log, own1.log). On the given certificate the referee's
arb program finds 0 failing lines and C(16) <= 1.61133, C(2048) <= 1.00498, D(0.01) = 4.395625e27; its own independent
certificate (7,913 levels) gives D(0.01) = 4.395626e27.

## Credit
Krenn, Suppakitpaisarn and Wagner (the multi-base O(log n / log log n) theorem this makes explicit); Craigen (signed groups and
the Golay-to-Hadamard step); Seberry (the first linear bound); Turyn (Golay lengths 2^a 10^b 26^c); Livinskyi and Du-Jiang (the
slopes 3/13 and 3/20); Chudnovsky (the preprint behind the conditional remark).

AI assistance: the programs and the first write-up were produced with AI assistance and checked by independently written
programs and an internal referee; the author is responsible for every statement.
