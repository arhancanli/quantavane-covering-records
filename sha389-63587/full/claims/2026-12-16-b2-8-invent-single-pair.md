# Claim (16 Dec 2026, D1 BSD, B-II.8 INVENT): a single Kolyvagin pair cannot certify all p; what an all-p certificate must contain (two proved obstruction lemmas, one dated negative)

STATUS: UNREFEREED. TIER: 5 (obstruction lemmas; elementary given the cited definitions). Nothing here certifies a prime.

## 0. Intuition
The idea tested: build ONE algebraic object, a Heegner-type point attached to a fixed pair (l1, l2) of Kolyvagin primes,
compute an explicit integer (a norm) from it, and conclude Sha(389a1)[p^oo] = 0 for every p not dividing that integer.
Why it cannot work: "nonzero mod p" only means something for a Kolyvagin class, and a Kolyvagin class at l exists mod p
only when p divides both l + 1 and a_l. A fixed l therefore speaks about finitely many p; for every other p the object
is not a class at all, so its norm being a p-unit says nothing about Sha. The units: a derived Heegner point lives in
E(K[n]) (K[n] the ring class field, [K[n]:K] = prod (l+1)/u), the Kolyvagin class in H^1(K, E[M]) with M | gcd(l+1, a_l).
Extremal case: p = 3, l = 5 (l + 1 = 6, a_5 = -3 for 389a1, gcd(6, 3) = 3): there the pair speaks, and the
lane computed v_3 = +-1 (two programs). Hypothesis doing the work: Kolyvagin's congruence conditions, not any property of E.
Toolbox: Gross 1991 (Kolyvagin's work, Prop. 3.7 / 4.1 definitions), Kolyvagin 1991 structure theorem, Gross-Zagier,
Lemma G and Lemma E of this lane (claims/2026-12-15-b2-4-*, b2-3-*).

## 1. Lemma S (single-set obstruction). PROVED.
Let K be an imaginary quadratic field satisfying the Heegner hypothesis for N = 389, L a FINITE set of primes inert in K
and prime to 389 * disc(K) * p, and M >= 1. Kolyvagin's class c_M(n) in H^1(K, E[M]) is defined (Gross 1991, sec. 3-4;
Kolyvagin 1991) for squarefree n != 1 whose prime factors l are inert in K with M | l + 1 and M | a_l, and the Kolyvagin bound
on Sel_{p^k}(E/K) uses only classes c_M(n) with p | M. Hence the set of primes p about which the Heegner points over
{K[n] : n | prod L, n != 1} carry Kolyvagin information is contained in the finite set of prime divisors of
prod_{l in L} gcd(l + 1, a_l).
Proof. Write G_l = Gal(K[l]/K[1]), cyclic of order l + 1 with generator sigma_l, D_l = sum_{i=1}^{l} i sigma_l^i,
D_n = prod D_l. The identity (sigma_l - 1) D_l = l + 1 - Tr_l and the Euler-system relation Tr_{K[n]/K[n/l]} y_n =
a_l y_{n/l} give (sigma_l - 1) D_n y_n = (l + 1) D_{n/l} y_n - a_l D_{n/l} y_{n/l} (Gross 1991, Lemma 3.3 / Prop. 3.6).
The right side lies in M E(K[n]) for every Heegner system when M | l + 1 and M | a_l is imposed: this is how
D_n y_n mod M becomes G_n-invariant and descends (E(K[n])[M] = 0 and H^1(G_n, E(K[n])) arguments, Gross Prop. 3.7) to
c_M(n). For fixed l, gcd(l + 1, a_l) is a fixed nonzero integer (l + 1 >= 3), so only its prime divisors are admissible M's
prime factors. QED. (Remark, not used: for p not dividing l + 1 the derived point is not G_l-invariant mod p for a
generic Heegner system, so there is no natural class at all; the definition above already excludes those p.)
Consequence: "nonvanishing of an explicit algebraic integer mod p for all p outside its norm" is ill-posed for a fixed
pair: outside the finite set the object is not a class. This sharpens the 15 Dec negative (a) (objects attached to finitely
many l see only p | l + 1) to the exact divisibility condition, including a_l.

## 2. Repair attempts (two, as the protocol asks)
R1 (no derivative: n = 1). The basic Heegner point y_K = Tr y_1 in E(K): for 389a1 the sign of E/K is -1 and ord L(E/K) =
2 + ord L(E^D) >= 3, so by Gross-Zagier h(y_K) = c L'(E/K, 1) = 0 and y_K is torsion; y_K is a torsion point
(fix S3: E(K)_tors = 0 was asserted, not shown; torsion suffices: a torsion point gives no Kolyvagin bound at any p). No information at any p. FAILS (proved).
R2 (all l, one p-independent number). Replace the fixed pair by the Kolyvagin integers v(l) for ALL l and ask for one
fixed integer M with c(l) = +-M A_l (DE-389). That is exactly the conjecture already isolated (Thm B2.2 / Lemma E): no
weaker statement suffices for the Kolyvagin route. FAILS as an avoidance of DE-389 (it IS DE-389).
R3 (Iwasawa side, all p by one rational number). Kato at every p gives char(X_p) | L_p. If a p-adic BSD formula held at
every p in EXACT form (leading term of L_p = unit * L''(E,1)/(Omega Reg_oo) * Reg_gamma * prod c_v), the rational number
L''(E,1)/(2 Omega Reg_oo) = 1 (numerically, 30 digits, lane step 2) would give Sha[p^oo] = 0 at every p. Lemma W below shows
the mod-p version of this route cannot be uniform, so only the exact formula would do, and that formula (Burns-Kurihara-Sano
Conj. 1.5 type; rank 2) is open. FAILS as a theorem; it names what an all-p proof must contain.

## 3. Lemma W (mod-p certificates are never uniform). PROVED (conditional part stated as such).
For good ordinary p >= 5 the mod-p certificate T_2(p) != 0 is EQUIVALENT (Skinner-Urban, 389 || N) to v_p(#Sha[p^oo]) = 0
AND v_p((#E~(F_p)_p)^2 Reg_gamma(p)) = 0. Hence the certificate T_2 != 0 (mod p) is unavailable at every
prime with p | (#E~(F_p))^2 Reg_gamma ("regulator-Wieferich" prime; fix W1: a claim about ANY mod-p proof is not proved). Such primes exist (16,231, SW Rem. 12.4). Under the heuristic that v_p(Reg_gamma) > 0 with
probability ~ 1/p independently, sum 1/p diverges, so infinitely many are expected (heuristic only, not proved). At each of
them one needs L_p mod p^2 (Lemma FQ: the level-p^3 run). So an all-p proof must use the leading term EXACTLY, not mod p.

## 4. Test asked by the brief: can the norm be computed exactly?
Yes in principle for the smallest pair, but it is moot: by Lemma S its prime factors outside {p : p | gcd(l+1, a_l)} carry
no Sha information, and inside that set the lane already has the exact values (v_3 = +-1 at l = 5, 41 (A, B), 59 (A);
v_5 = +-2 at l = 19; claims b2-3, b2-4). DATED NEGATIVE 16 Dec 2026 00:1x +0400: the single-pair route cannot certify all p
(Lemma S); the Kolyvagin route reduces to DE-389 (R2); the Iwasawa route needs the exact p-adic BSD formula (R3, Lemma W).

## 5. Next attacks (in order)
1. A p-independent INTEGRALITY statement weaker than BKS Conj. 1.5 but enough for "all p > X": e.g. the derived Kato
   element over Z[1/6*389] (not Z_p) lies in a lattice whose index is the rational number L''/(Omega Reg_oo); test whether
   Kato's zeta element construction (Siegel units, integral over Z[1/6N]) gives this integrally before p-adic completion.
2. p = 7 test of M = +-2 (DE-389 prediction v_7 = +-2) by Kurihara numbers, if Kim 2203.12161 Thm 2.3 fixes the constant.
3. R1 p = 16,231 via the running level-p^3 job (coordinator's).

## Fixes (REFEREE_B28, applied 16 Dec 2026 00:4x +0400, D1 step B-II.9)
S1. Lemma S is restated for n != 1 (n = 1 gives c_M(1) = Kummer image of y_K, defined for every M). With n = 1 included the
    lemma holds only together with R1 (y_K torsion by Gross-Zagier, so c_M(1) carries no bound at any p).
S2. "exactly when" -> "when" (the converse is not proved; the Remark says so).
S3. R1 now uses only that y_K is torsion (E(K)_tors = 0 had been asserted without proof).
W1. Lemma W's conclusion is now the proved form: the certificate T_2 != 0 (mod p) is unavailable at every prime with
    p | (#E~(F_p))^2 Reg_gamma. The earlier sentence about "any proof that reads L_p only mod p" is withdrawn (no argument that
    two scenarios share L_p mod p). Infinitude of such primes remains a heuristic.
