# Claim B-II.12 (16 Dec 2026 02:2x +0400, `date` checked): Lemma SS-FQ - Theorem 2's regulator unit r0 at a supersingular prime is 4 D(p) mod p, a Fermat-quotient determinant (O(p) time, < 2 MB); memory-light Theorem 2 pipeline for the 11 supersingular primes in (48,859, 100,000)

STATUS: PENDING FRESH REFEREE. TIER: 5 (a per-prime tool: it removes PARI's p-adic regulator, whose exact [p+1]P needed ~1 GB at
p = 45,161 and grows ~p^2, from Theorem 2 of claims/2026-11-25-sha389-certificate.md). It proves Sha(389a1)[p^oo] = 0 at NO prime by
itself; certificates come from the runner (section 4) and count only after its checker PASS and a referee.

E = 389a1 [0,1,1,-2,0] (a1 = 0, a3 = 1), P1 = (-1,1), P2 = (0,0), P1 + P2 = (1,0), P1 - P2 = (4,8), E(Q) = Z P1 + Z P2, c_389 = 1.

## 0. Intuition
r0 is the omega-coordinate of the D_p-valued regulator. At a supersingular p every point m P (m = p + 1 = #E(F_p)) lies in E_1(Q_p),
its formal parameter t has v_p(t) >= 1, and to precision p^2 the height is just -2 log_p(t/d) = p q_p(a) (Lemma FQ (b), whose proof
never used ordinarity except to name a sigma function: here EVERY sigma_c with c in Z_p gives the same value mod p^2). The eta-part
g = -(log P)^2 is O(p^2), and the Frobenius column of omega is O(p) in BOTH coordinates (phi(Fil^1) in pD) while its eta-entry is
EXACTLY of valuation 1 (supersingular: phi^2 = -p). So converting (omega, eta) to (omega, F omega) moves only O(p) terms into the
omega-coordinate: r0 == det(f)/log_p(1+p)^2 == 4 D(p). Units: f has valuation 1, det f valuation 2, log_p(1+p)^2 valuation 2.
Limit: a prime with D(p) = 0 (regulator-Wieferich) is NOT certified (Theorem 2 needs r0 a unit); none of the 28 supersingular p < 10^5.

## 1. Statement
**Lemma SS-FQ.** Let p >= 7 be supersingular for E (a_p = 0), p != 389, m = p + 1. For P in {P1, P2, P1 + P2} let
a(P) = -psi_{m-1}(P) psi_{m+1}(P) mod p^2 (division-polynomial values), h(P) = q_p(a(P)) / (2 m^2) mod p, q_p(a) = (a^(p-1) - 1)/p,
D(p) = h(P1) h(P2) - <P1,P2>^2, <P1,P2> = (h(P1+P2) - h(P1) - h(P2))/2 (all in F_p). Let r0 be Theorem 2's quantity: with PARI's
D_p-valued height h_E(P) = f(P) omega + g(P) eta (eta = x omega; bilinear by polarisation), Y = det(f(Pi,Pj)), X = det(f - g) - Y,
the regulator Reg = (Y omega - X eta)/log_p(1+p)^2 written as u omega + w F omega (F omega = Fr11 omega + Fr21 eta, PARI
ellpadicfrobenius), r0 = u mod p (= program A's ellpadicregulator route and program B's assembly in code/sha389_{A,B}.py). Then
    r0 == 4 D(p)  (mod p).
Hence Theorem 2's certificate condition "S(p) = T_2(p)/r0 a unit" is equivalent to: T_2(p) != 0 and D(p) != 0 (mod p).

## 2. Proof
Inputs. (I1) PARI's definition (ellpadicheight doc, pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html, read 16 Dec): for Q in
E(Q) in the kernel of reduction at p with non-singular reduction at every prime, f(Q) = log_p(denominator(x(Q))) - 2 log_p(sigma(Q))
with sigma = ellsigma (the p-adic sigma with -(log sigma)'' = x + b2/12, i.e. constant c = b2/12 = 1/3 in Z_p) and
g(Q) = -(log_E Q)^2; f, g are quadratic forms, extended to E(Q) by f(P) = f(mP)/m^2. (I2) Lemma FQ (../claims/2026-11-26-g4-sha389-fq-regulator.md,
refereed with fixes REFEREE_20261126_bsd_FQ_LOC.md), steps (b), (c): for Q = mP with t = -x/y, x(Q) = a/d^2:
log_p(t/d) == -(1/2) log_p(a) == (p/2) q_p(a) mod p^2, a = -psi_{m-1} psi_{m+1} mod p^2 (Ayad gcd = 1; re-checked exactly for m <= 12
by program DA's self-test). (I3) Crystalline Frobenius phi on D = Z_p omega + Z_p eta (good reduction, p >= 5): phi(Fil^1) in pD
(Mazur, "Frobenius and the Hodge filtration", Bull. AMS 78 (1972); Katz, Travaux de Dwork) and phi^2 - a_p phi + p = 0.
Step 1 (f mod p^2). Write log_p(sigma(Q)/t) = log(z/t) + log(sigma(z)/z), z = log_E(t). With a1 = 0, z/t = 1 + O(t^2) and
log(sigma(z)/z) = -(c/2) z^2 - sum_{k>=2} c_k z^(2k)/(2k(2k-1)) (c_k the Laurent coefficients of the Weierstrass p-function); all
coefficients of degree < p - 1 are p-integral (denominators are products of integers < p). [REFEREE_B212 fix 1, 16 Dec 2026:
the bound on the remaining denominators, proved.] Write log(sigma/t) as a power series in t: -(log sigma)'' = x(t) + c in the
variable z, dz = omega(t) dt, with x in t^-2 Z_p[[t]] and omega in Z_p[[t]] (minimal model, p >= 5), and z/t = 1 + t^2/3 + ... in
Z_p-coefficients up to one integration. Each of the (at most two) integrations divides the t^n coefficient by an integer <= n + 1,
so the p-power in the denominator of the t^n coefficient is at most p^(2 log_p(n+1)); with v_p(t) >= 1 every term of degree n >= 2
has valuation >= n - 2 log_p(n+1) >= 2 for p >= 7 (n = 2, 3 give n >= 2 with p-integral coefficients since n + 1 < p; for n >= 4,
n - 2 log_7(n+1) >= 2). Degree-1 and constant terms vanish (log(sigma/t) = O(t^2)). So log_p(sigma(Q)/t) == 0 mod p^2 for p >= 7. Hence
f(Q) = -2 log_p(t/d) == -p q_p(a(P)) mod p^2 (I2), and f(P) = f(mP)/m^2 == -2 p h(P) mod p^2. By polarisation the f-Gram matrix is
-2p (h-Gram) mod p^2, so Y = det f == 4 p^2 D(p) mod p^3.
Step 2 (g). log_E(P) = z(mP)/m has valuation >= 1, so every entry g(Pi,Pj) = -log(Pi) log(Pj) has valuation >= 2.
Step 3. g is rank one, so X = det(f - g) - det f = -(f11 g22 + f22 g11 - 2 f12 g12): valuation >= 1 + 2 = 3.
Step 4 (Frobenius). By (I3) phi(omega) = p v with v in D, so v_p(Fr11), v_p(Fr21) >= 1. If v were in Fil^1 + pD then phi(v) would lie
in pD; but phi(v) = phi^2(omega)/p = -omega (a_p = 0) is not in pD. So the eta-coordinate Fr21/p of v is a unit: v_p(Fr21) = 1.
Step 5. -X eta/lg^2 = w F omega - w Fr11 omega with w = -X/(lg^2 Fr21), lg = log_p(1+p) = p(1 - p/2 + ...): v_p(w) >= 3 - 2 - 1 = 0,
so u = Y/lg^2 - w Fr11 == Y/lg^2 == 4 D(p) mod p.  QED.
(Remark: the same steps give w == X/(p^2 Fr21) mod p; not needed.)
(Basis independence, REFEREE_B212 fix 3, 16 Dec 2026: mod p the omega-coordinate u is the SAME in the bases (omega, eta) and
(omega, F omega), and for either row/column reading of PARI's ellpadicfrobenius matrix, because both corrections carry a factor
of valuation >= 1 (Step 4); the referee verified u_col = u_row = Y/lg^2 at 107, 599, 1049, 2957. So the lemma does not depend on
which basis PARI's ellpadicregulator uses.)
(Checker, REFEREE_B212 fix 2: the lemma is stated for p >= 7; code/b213_ss2_check.py (B-II.13) is b212_ss2_check.py with the
admissibility test p >= 7 instead of p >= 5, same pinned sources; no number changes since a_5 = -3 != 0.)

## 3. Computations (all reproducible; cwd research/millennium/bsd/full; R = runs/ss2_20261216)
(a) Supersingular primes < 100,000 by two programs: code/b212_ap_A.py (numpy, Legendre symbol from a table of squares) and
code/b212_ap_B.c (C, histogram matching of y^2 + y against f(x)): identical 28-prime lists (R/ap_A.log, R/ap_B.log; 9,589 primes each).
The 11 in (48,859, 100,000): **58631, 61751, 62801, 65003, 66571, 66851, 75431, 79979, 88651, 90227, 94343**.
(b) D(p) by two programs: code/b212_D_A.py (Python, memoised top-down division polynomials mod p^2, own Euler-criterion a_p,
<,> = (h3 - h1 - h2)/2, exact self-test bad = 0) and code/b212_D_B.c (C __int128, linear sweep of all psi_n, n <= m + 1, own a_p,
polarisation via P1 - P2 = (4,8): <,> = (h(P1+P2) - h(P1-P2))/4): D_A = D_B at all 28 (R/D_A.log, R/D_B.log, ~1 s total).
D at the 11: 1377, 1900, 28590, 13075, 596, 53841, 70445, 28384, 39113, 51960, 42602 (all != 0, so r0 = 4D is a unit at all 11).
(c) r0 == 4 D EXACTLY against every existing Theorem 2 record (code/b212_cmp.py, R/cmp.log): 40 records (program A and B jsonl in
runs/, plus PARI-direct ellpadicregulator at 107, 599, 1049, 2957, 6661, 8263, 9397, 9551 via code/b212_pari_small.py, R/pari_small.log)
at ALL 17 supersingular primes < 48,859; r0/D = 4 at every one. RESULT B212-CMP VERDICT PASS; reds (record r0 + 1, DB D + 1,
constant 1 instead of 4) all detected.
(d) Mechanism check (R/pari_small.log, MECH lines, 8 primes): v(Fr11) = v(Fr21) = 1; v(f) = 1, v(g) = 2; f/p == -2 h(P) mod p for P1, P2.
(e) T_j at supersingular p: T_j(p) (certificate claim, sec. 0) does not involve a_p, so the fast pair H, G of claim B-II.10 computes it
unchanged. Smoke R/smoke: 107, 599, 2957 T = A/B records, checker PASS, 8/8 reds; R/rec4 (31,799 .. 45,161): see section 5.

## 4. Runner and checker
runs/ss2_20261216/run_ss2.zsh (one child at a time, nice 10, memguard MEM_MB = 200 (measured peak 2.2 MB), TMO, load/mem/disk gate,
STOP file, resumable done.txt, at most 3 attempts) runs DA, DB, H, G per prime; checker code/b212_ss2_check.py: own a_p = 0, T_H = T_G,
exactsum 0 both, T0 = T1 = 0, T2 != 0, D_A = D_B, r0 = 4D recomputed and != 0, S = T2/r0 recomputed, attempts identical, sources pinned
(sha256 of H.c, G.c, table, D_A.py, D_B.c), --prior agreement with A/B records; reds T2, D, ap, exactsum, drop, T2 = 0, D = 0, unpinned.
Start (coordinator): cd $BSD/full/runs/ss2_20261216 && nohup zsh run_ss2.zsh ss_primes_48859_100000.txt ss2_main >/dev/null 2>&1 &!
Re-run of the checks: PY=~/quantavane-engine/.venv/bin/python; $PY -I code/b212_ap_A.py 4 100000; cc -O2 -o apB code/b212_ap_B.c && ./apB 4 100000;
$PY -I code/b212_D_A.py <primes>; cc -O2 -o DB code/b212_D_B.c && ./DB <p>; $PY -I code/b212_cmp.py R/D_A.log R/D_B.log runs R/pari_small.log --red;
PARI control: "/Volumes/Extreme SSD/quantavane-archive/bsd/venv/bin/python" -I -B code/b212_pari_small.py 107 599 1049 2957 6661 8263 9397 9551 (257 MB, 22 s).

## 5. Results of this step's runs
R/rec4 (02:21-02:26, killed by me at 02:26:44 on coordinator order, during 45,161): 31,799, 34,781, 36,263 COMPLETE, checker with
--prior runs: CERT each, T and r0 identical to the program-A/B records (T_2 2925/7841/20930, r0 17362/21311/10465, S = 2); R/rec4_check.log.
Wall per prime at load ~90: DA 1 s, DB 1 s, H 26-28 s, G 42-59 s (~7.2e-8 p^2 s wall); peak RSS 2.2 MB.
Estimate for the 11 new primes (sum p^2 = 6.13e10): ~4,400 s wall (~75 min) one process, < 3 MB. NOT run here (coordinator starts).
Prediction (S = 2 at all 45 earlier evaluations): T_2(p) == 8 D(p) mod p, e.g. T_2(58,631) = 11,016; NOT required by Theorem 2.
