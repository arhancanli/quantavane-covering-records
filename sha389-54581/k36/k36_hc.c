/* k36_hc.c (K-36, 17 Dec 2026). Second program for c_0, c_1, c_2 of L_p(389a1, T) mod p^2: HECKE-COSET CONVOLUTION (HC).
   Written from scratch; shares no code with k35 (only the input table of plus modular symbols, format "1 N" + phi[0..N]).
   Method (proofs in claims/2026-12-17-k36-b3-16231-second-program-hecke-coset.md, Sec. 3):
     [r] = phi(oo -> r) (plus symbol, Gamma0(N)-invariant, period 1); phi[x] = phi(g(0 -> oo)) for g in SL2(Z) with bottom
     row in the class x of P^1(Z/N) (index c/d mod N, or N for d = 0).
     First moment of a path pi:  m1(pi) == alpha^-1 sum_{t<p} t [ (pi + t)/p ]  (mod p).  For a unimodular piece g = [A B; C D]
     the p matrices [1 t; 0 p] g lie in the cosets SL2(Z) delta_s, delta_s = [1 s; 0 p] (s = (B + tD)/(A + tC) mod p) or
     delta_oo = [p 0; 0 1] (A + tC == 0); [1 t; 0 p] g = gamma delta_s with bottom row of gamma = (pC, D - sC) resp. (C, pD).
     Hence sum_t t phi(...) = sum_s t(s) F_x(s), F_x(s) = Tab[class(pC : D - sC)][s] depends only on x = class(C : D) mod N,
     and t(s) = -A/C - 1/(C^2 (s - D/C)) (C != 0 mod p), t(oo) = -A/C;  t(s) = (sA - B)/D (C == 0 mod p).
     So everything reduces to the cyclic convolutions Conv_x(z) = sum_{s != z} F_x(s) / (s - z) over Z/p: (N+1) p^2 MACs.
     Then the Manin continued fraction of b/p^2 and the Taylor expansion of binom(s(x), j) on each ball b + p^2 Z_p.
   Usage:  k36_hc TABLE all p [red]        -> "HC p a_p c0 c1 c2 tpmismatch n nballs n secs s"
           k36_hc TABLE brute p [red]      -> same, first moments by direct level-p^3 sums (small p; also checks per-ball m1)
           k36_hc TABLE riem p [red]       -> "RIEM p a_p c0 c1 c2": plain level-p^3 Riemann sums (small p)
           k36_hc TABLE part p K k OUTDIR  -> OUTDIR/hc_part_k.bin (Conv rows x in part k of K), START/RESULT lines
           k36_hc TABLE final p K OUTDIR   -> reads the K parts, prints the HC line
   Memory at p = 16231: Tab 12.7 MB + F 12.7 MB + Conv 12.7 MB + inverses; under 80 MB.                                 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
typedef int64_t i64; typedef uint64_t u64; typedef __int128 i128;
static int N; static i64 phi[4096]; static i64 invN[4096];
static i64 P, P2, P3, AL2, AIN2, AIN1, AP; static uint32_t *invp; static uint32_t *hh;
static uint16_t *Tab, *F; static uint32_t *Conv; static i64 *H0f, *H1, *Finf;
static i64 md(i64 a, i64 m){ a %= m; return a < 0 ? a + m : a; }
static i64 inv_(i64 a, i64 m){ i64 r0 = m, r1 = md(a, m), s0 = 0, s1 = 1;
  while(r1){ i64 q = r0 / r1, t = r0 - q*r1; r0 = r1; r1 = t; t = s0 - q*s1; s0 = s1; s1 = t; }
  if(r0 != 1){ fprintf(stderr, "not invertible\n"); exit(9); } return md(s0, m); }
static inline int cls(i64 c, i64 d){ c = md(c, N); d = md(d, N); return d ? (int)(c * invN[d] % N) : N; }
static i64 fdiv(i64 a, i64 b){ i64 q = a / b; if((a % b) && ((a < 0) != (b < 0))) q--; return q; }
/* [n/m] = phi(oo -> n/m) by the convergents h_k/k_k: piece g_k = [h_k, e h_{k-1}; k_k, e k_{k-1}], e = (-1)^(k-1) */
static i64 br(i64 n, i64 m){
  if(m == 0) return 0; if(m < 0){ n = -n; m = -m; }
  i64 a = fdiv(n, m), x = m, y = n - a*m, kp = 0, kc = 1, s = phi[N]; int j = 0;   /* piece 0: bottom row (1, 0) */
  while(y){ a = x / y; i64 r = x - a*y; x = y; y = r; j++;
    i64 kn = ((a % N) * kc + kp) % N; kp = kc; kc = kn;
    s += phi[cls(kc, (j & 1) ? kp : -kp)]; }
  return s; }
static i64 powm3(i64 b, i64 e){ i128 r = 1, x = md(b, P3); while(e){ if(e & 1) r = r * x % P3; x = x * x % P3; e >>= 1; } return (i64)r; }
static i64 *Lb0, *ib0;            /* Lb0[b0] = log(b0^(p-1))/p mod p^2 ; ib0[b0] = b0^-1 mod p^2 */
static i64 lgp(i64 b0){ i64 z = powm3(b0, P - 1); i64 w = (z - 1) / P;   /* z = 1 + p w (mod p^3), w mod p^2 */
  return md(w - (i64)((i128)P * md(w * w % P2, P2) % P2 * inv_(2, P2) % P2), P2); }
static i64 IG;                    /* (log((1+p)^(p-1))/p)^-1 mod p^2 */
static i64 sval(i64 b){ /* s(b) = log<b>/log(1+p) mod p^2, b a unit, any size; uses b mod p^3 */
  i64 b0 = b % P, m = (b / P) % P2; i64 v = (i64)((i128)m * ib0[b0] % P2);   /* b = b0 (1 + p v) mod p^3 */
  i64 l1 = md(v - (i64)((i128)P * (v % P) % P2 * (v % P) % P2 * inv_(2, P2) % P2), P2);  /* log(1+pv)/p mod p^2 */
  i64 L = md(Lb0[b0] + (i64)((i128)(P - 1) * l1 % P2), P2);
  return (i64)((i128)L * IG % P2); }
static i64 ap_count(i64 p){ i64 *sq = calloc(p, sizeof(i64)); for(i64 y = 0; y < p; y++) sq[(y*y + y) % p]++;
  i64 c = 1; for(i64 x = 0; x < p; x++) c += sq[md(x*x % p * x + x*x - 2*x, p)]; free(sq); return p + 1 - c; }
static void setup(char *tf, i64 p, int red){
  FILE *f = fopen(tf, "r"); i64 Dt; if(!f || fscanf(f, "%lld %d", (long long*)&Dt, &N) != 2 || N >= 4095){ fprintf(stderr, "table\n"); exit(3); }
  for(int i = 0; i <= N; i++) if(fscanf(f, "%lld", (long long*)&phi[i]) != 1){ fprintf(stderr, "table\n"); exit(3); } fclose(f);
  if(red) phi[5] += 1;
  for(int i = 1; i < N; i++) invN[i] = inv_(i, N);
  P = p; P2 = p*p; P3 = P2*p; AP = ap_count(p); if(md(AP, p) == 0 || N % p == 0){ fprintf(stderr, "bad p\n"); exit(5); }
  i64 al = md(AP, P2); for(int it = 0; it < 8; it++) al = md(AP - p * inv_(al, P2), P2);        /* unit root mod p^2 */
  if(md((i64)((i128)al * al % P2) - (i64)((i128)md(AP, P2) * al % P2) + p, P2)){ fprintf(stderr, "alpha\n"); exit(6); }
  AL2 = al; AIN2 = inv_(al, P2); AIN1 = AIN2 % p;
  invp = malloc(sizeof(uint32_t) * p); invp[0] = 0; for(i64 i = 1; i < p; i++) invp[i] = (uint32_t)inv_(i, p);
  Lb0 = calloc(p, sizeof(i64)); ib0 = calloc(p, sizeof(i64));
  for(i64 b0 = 1; b0 < p; b0++){ Lb0[b0] = lgp(b0); ib0[b0] = inv_(b0, P2); }
  i64 g = lgp(1 + p); IG = inv_(g, P2); }
/* self-tests of the symbol evaluator: T_2, T_3 Hecke relations, periodicity, plus-symmetry, on 2000 rationals */
static i64 selftest(void){ i64 bad = 0; unsigned s = 12345;
  i64 a2 = ap_count(2), a3 = ap_count(3);
  for(int i = 0; i < 2000; i++){ s = s * 1103515245u + 12345u; i64 m = 1 + (s >> 8) % 100000; s = s * 1103515245u + 12345u; i64 n = (s >> 4) % (3*m) - m;
    i64 r = br(n, m);
    if(br(n + m, m) != r || br(-n, m) != r) bad++;
    if(br(n, 2*m) + br(n + m, 2*m) + br(2*n, m) != a2 * r) bad++;
    if(br(n, 3*m) + br(n + m, 3*m) + br(n + 2*m, 3*m) + br(3*n, m) != a3 * r) bad++; }
  return bad; }
/* Tab[y][s] = phi(gamma_y delta_s (0 -> oo)), gamma_y = [1 0; y 1] (y < N), [0 -1; 1 0] (y = N); s = p means delta_oo */
static void build_tab(void){ i64 W = P + 1; Tab = malloc((size_t)(N + 1) * W * 2);
  for(i64 y = 0; y <= N; y++) for(i64 s = 0; s <= P; s++){ i64 v;
    if(s == P) v = (y < N) ? br(1, y) - br(0, 1) : br(0, 1);
    else v = (y < N) ? br(1, y) - br(s, y*s + P) : br(0, 1) - br(-P, s);
    Tab[y * W + s] = (uint16_t)md(v, P); } }
static void build_F(void){ i64 W = P + 1; F = malloc((size_t)(N + 1) * W * 2); H0f = calloc(N + 1, 8); H1 = calloc(N + 1, 8); Finf = calloc(N + 1, 8);
  for(i64 x = 0; x <= N; x++){ i64 CN = (x < N) ? x : 1, DN = (x < N) ? 1 : 0, h0 = 0, h1 = 0;
    for(i64 s = 0; s < P; s++){ i64 v = Tab[cls(P * CN, DN - s * CN) * W + s]; F[x * W + s] = (uint16_t)v; h0 += v; h1 += s * v % P; }
    i64 v = Tab[cls(CN, P * DN) * W + P]; F[x * W + P] = (uint16_t)v; Finf[x] = v; H0f[x] = h0 % P; H1[x] = h1 % P; }
  hh = malloc(sizeof(uint32_t) * 2 * P); for(i64 u = 0; u < 2*P; u++) hh[u] = (u == P) ? 0 : invp[md(u - P, P)]; }
static void conv_rows(i64 lo, i64 hi, uint32_t *out){ i64 W = P + 1; uint32_t *row = malloc(sizeof(uint32_t) * P);
  for(i64 x = lo; x < hi; x++){ for(i64 s = 0; s < P; s++) row[s] = F[x * W + s];
    for(i64 z = 0; z < P; z++){ const uint32_t *h = hh + P - z; u64 acc = 0;          /* h[s] = 1/(s - z), 0 at s = z */
      for(i64 s = 0; s < P; s++) acc += (u64)row[s] * h[s];
      out[(x - lo) * P + z] = (uint32_t)(acc % (u64)P); } }
  free(row); }
/* sum_t t phi([1 t; 0 p] g (0 -> oo)) mod p and sum_t phi(...) mod p, for g = [A B; C D] (A,B,Cp,Dp mod p; x = class mod N) */
static inline void piece(i64 A, i64 B, i64 Cp, i64 Dp, int x, i64 *st, i64 *s0){ i64 W = P + 1;
  if(Cp){ i64 ic = invp[Cp], z = Dp * ic % P;
    i64 hit = md(H0f[x] - F[x * W + z] + Finf[x], P);
    *s0 = hit; *st = md(-(A * ic % P) * hit % P - (i64)Conv[x * P + z] * (ic * ic % P) % P, P); }
  else { i64 id = invp[Dp]; *s0 = H0f[x]; *st = md((A * H1[x] % P - B * H0f[x] % P) * id % P, P); } }
static i64 brute_st(i64 b){ i64 acc = 0; for(i64 t = 0; t < P; t++) acc = md(acc + t * md(br(b + t * P2, P3), P), P); return acc; }
static void assemble(int brute, double t0){
  i64 c[3] = {0, 0, 0}, tpmis = 0, m1mis = 0, nb = 0, i2p = inv_(2, P), i2 = inv_(2, P2), ia2 = AIN2 * AIN2 % P2;
  i64 *bp = malloc(sizeof(i64) * P); for(i64 b0 = 0; b0 < P; b0++) bp[b0] = br(b0, P);
  for(i64 b = 1; b < P2; b++){ if(b % P == 0) continue; nb++;
    /* convergents of b/p^2 (a_0 = 0): h, k mod p, k mod N; pieces g_j = [h_j, e h_{j-1}; k_j, e k_{j-1}] */
    i64 hp = 1, hc = 0, kpp = 0, kcp = 1, kpN = 0, kcN = 1, sym = phi[N], st = 0, s0 = 0, a1, a0;
    piece(0, md(-1, P), 1, 0, N, &a1, &a0); st += a1; s0 += a0;             /* g_0 = [0 -1; 1 0] */
    u64 x = (u64)P2, y = (u64)b; int j = 0;
    while(y){ u64 q = x / y, r = x - q*y; x = y; y = r; j++; i64 qq = (i64)(q % (u64)(P * N));
      i64 hn = (qq % P * hc + hp) % P; hp = hc; hc = hn;
      i64 kn = (qq % P * kcp + kpp) % P; kpp = kcp; kcp = kn;
      i64 knN = (qq % N * kcN + kpN) % N; kpN = kcN; kcN = knN;
      i64 e = (j & 1) ? 1 : -1; int cx = cls(kcN, e * kpN); sym += phi[cx];
      piece(hc, md(e * hp, P), kcp, md(e * kpp, P), cx, &a1, &a0); st += a1; s0 += a0; }
    st %= P; s0 %= P;
    if(md(s0 - (md(AP, P) * md(sym, P) - md(bp[b % P], P)), P)) tpmis++;          /* T_p: sum_t [(b + t p^2)/p^3] */
    if(brute){ i64 bs = brute_st(b); if(bs != st) m1mis++; st = bs; }
    i64 m1 = st * AIN1 % P;                                                         /* first moment of nu_(oo -> b/p^2) */
    i64 mu0 = md(md(sym, P2) - AIN2 * md(bp[b % P], P2) % P2, P2);                  /* phi_alpha(oo -> b/p^2) */
    i64 sb = sval(b), f2 = (i64)((i128)sb * md(sb - 1, P2) % P2) * i2 % P2, w = invp[b % P] * m1 % P;
    c[0] = (c[0] + ia2 * mu0) % P2;
    c[1] = (c[1] + ia2 * ((sb * mu0 + P * w) % P2)) % P2;
    c[2] = (c[2] + ia2 * ((f2 * mu0 % P2 + P * (md(2 * (sb % P) - 1, P) * i2p % P * w % P)) % P2)) % P2; }
  printf("HC %lld %lld %lld %lld %lld tpmismatch %lld nballs %lld secs %.1f", (long long)P, (long long)AP, (long long)c[0], (long long)c[1],
         (long long)c[2], (long long)tpmis, (long long)nb, (double)(clock() - t0) / CLOCKS_PER_SEC);
  if(brute) printf(" m1mismatch %lld", (long long)m1mis); printf("\n"); }
static void riem(double t0){ i64 c[3] = {0, 0, 0}, i2 = inv_(2, P2), ia3 = AIN2 * AIN2 % P2 * AIN2 % P2;
  for(i64 b = 1; b < P3; b++){ if(b % P == 0) continue;
    i64 mu = md(md(br(b, P3), P2) - AIN2 * md(br(b, P2), P2) % P2, P2), sb = sval(b), f2 = (i64)((i128)sb * md(sb - 1, P2) % P2) * i2 % P2;
    c[0] = (c[0] + ia3 * mu) % P2; c[1] = (c[1] + ia3 * mu % P2 * sb) % P2; c[2] = (c[2] + ia3 * mu % P2 * f2) % P2; }
  printf("RIEM %lld %lld %lld %lld %lld secs %.1f\n", (long long)P, (long long)AP, (long long)c[0], (long long)c[1], (long long)c[2], (double)(clock() - t0) / CLOCKS_PER_SEC); }
int main(int argc, char **argv){
  if(argc < 4) return 2; double t0 = clock(); i64 p = atoll(argv[3]);
  int red = (argc > 4 && !strcmp(argv[argc - 1], "red"));
  setup(argv[1], p, red);
  if(strcmp(argv[2], "part")){ i64 bad = selftest(); if(bad && !red){ printf("SELFTEST FAIL %lld\n", (long long)bad); return 7; }
    if(red) printf("SELFTEST(red) bad %lld\n", (long long)bad); }
  if(!strcmp(argv[2], "riem")){ riem(t0); return 0; }
  build_tab(); build_F();
  { i64 bad = 0; for(i64 y = 0; y <= N; y++) if(Tab[y * (P + 1) + P] != (uint16_t)md(phi[y], P)) bad++;    /* Tab[y][oo] = phi[y] */
    if(bad && !red){ printf("TABCHECK FAIL %lld\n", (long long)bad); return 7; } }
  if(!strcmp(argv[2], "all") || !strcmp(argv[2], "brute")){ Conv = malloc(sizeof(uint32_t) * (N + 1) * P); conv_rows(0, N + 1, Conv);
    assemble(!strcmp(argv[2], "brute"), t0); return 0; }
  if(!strcmp(argv[2], "part")){ i64 K = atoll(argv[4]), k = atoll(argv[5]), lo = (N + 1) * k / K, hi = (N + 1) * (k + 1) / K; char fn[4096], tmp[4200];
    printf("START hc part %lld/%lld p %lld rows [%lld,%lld)\n", (long long)k, (long long)K, (long long)P, (long long)lo, (long long)hi); fflush(stdout);
    uint32_t *out = malloc(sizeof(uint32_t) * (hi - lo) * P); conv_rows(lo, hi, out);
    snprintf(fn, sizeof fn, "%s/hc_part_%lld.bin", argv[6], (long long)k); snprintf(tmp, sizeof tmp, "%s.tmp", fn);
    FILE *o = fopen(tmp, "wb"); if(!o) return 8; for(i64 i = 0; i < (hi - lo) * P; i++){ uint16_t v = (uint16_t)out[i]; fwrite(&v, 2, 1, o); }
    if(fclose(o) || rename(tmp, fn)) return 8;
    printf("RESULT hc part %lld/%lld done secs %.1f\n", (long long)k, (long long)K, (double)(clock() - t0) / CLOCKS_PER_SEC); return 0; }
  if(!strcmp(argv[2], "final")){ i64 K = atoll(argv[4]); char fn[4096]; Conv = malloc(sizeof(uint32_t) * (N + 1) * P);
    for(i64 k = 0; k < K; k++){ i64 lo = (N + 1) * k / K, hi = (N + 1) * (k + 1) / K;
      snprintf(fn, sizeof fn, "%s/hc_part_%lld.bin", argv[5], (long long)k); FILE *o = fopen(fn, "rb"); if(!o){ fprintf(stderr, "missing %s\n", fn); return 8; }
      for(i64 i = 0; i < (hi - lo) * P; i++){ uint16_t v; if(fread(&v, 2, 1, o) != 1){ fprintf(stderr, "short %s\n", fn); return 8; } Conv[lo * P + i] = v; } fclose(o); }
    assemble(0, t0); return 0; }
  return 2; }
