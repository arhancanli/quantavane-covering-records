/* k35_ps1.c (K-35, 17 Dec 2026). Program O in C: c_0, c_1, c_2 of L_p(389a1, T) mod p^2 by ONE-STEP overconvergent
   modular symbols on Gamma0(389 p) (same mathematics as k35_O.py; independent coset representatives:
   R = [[1,0],[u,1]] for every class (u:1), u in [0, Np); CRT + egcd only for the N + p + 1 other classes).
   First moments mod p of nu_pi:  m1(pi) == alpha^-1 sum_t t ([(y+t)/p] - [(x+t)/p]),  pi = (x -> y);
   equivariance m1(gamma pi) == A^2 m1(pi) - A B m0(pi) (mod p);  c_j == sum_b alpha^-2 [f_j(b) m0_b + p f_j'(b) b^-1 m1_b].
   Usage:  k35_ps1 TABLE all p [red]            -> one line "PS1 p a_p c0 c1 c2 m0mismatch n secs"   (small p, in memory)
           k35_ps1 TABLE part p K k OUTDIR      -> OUTDIR/part_k.bin (m0,m1 mod p, uint16) for u in part k of K
           k35_ps1 TABLE final p K OUTDIR       -> reads the K parts, prints the PS1 line
           k35_ps1 TABLE time p U               -> seconds for the first U table entries (cost estimate)
   Memory: 4 bytes per class + O(N + p): about 26 MB at p = 16231.                                                    */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
typedef int64_t i64; typedef uint64_t u64; typedef __int128 i128;
static int N; static i64 phi[2000]; static i64 invN[2000];
static i64 P, P2, M, ALI1, ALI2, EN, EP; static i64 *invP;           /* ALI1 = alpha^-1 mod p, ALI2 = alpha^-1 mod p^2 */
static i64 md(i64 a, i64 m){ a %= m; return a < 0 ? a + m : a; }
static i64 inv(i64 a, i64 m){ i64 g = m, x = 0, y = 1, aa = md(a, m); while(aa){ i64 q = g / aa, t = g - q*aa; g = aa; aa = t; t = x - q*y; x = y; y = t; } if(g != 1){fprintf(stderr,"noninv\n"); exit(9);} return md(x, m); }
static i64 sym(i64 n, i64 m){                       /* [n/m]+ ; m = 0 -> cusp oo -> 0 */
  if(m == 0) return 0; if(m < 0){ n = -n; m = -m; }
  u64 u = (u64)m, v = (u64)md(n, m); i64 qp = 0, qc = 1, s = phi[N]; int k = 0;
  while(v){ u64 t = u / v, r = u - t*v; u = v; v = r;
    i64 qn = (i64)(((t % (u64)N) * (u64)qc + (u64)qp) % (u64)N); qp = qc; qc = qn; k++;
    i64 d = (k & 1) ? qp : (N - qp) % N;
    s += phi[d ? (qc * invN[d]) % N : N]; }
  return s; }
static i64 ap_count(i64 p){ int *sq = calloc(p, sizeof(int)); for(i64 y = 0; y < p; y++) sq[(y*y + y) % p]++;
  i64 c = 1; for(i64 x = 0; x < p; x++) c += sq[md(x*x % p * x + x*x - 2*x, p)]; free(sq); return p + 1 - c; }
static i64 idx(i64 C, i64 D){ i64 iN, iP, dN = md(D, N), dP = md(D, P);
  iN = dN ? md(C, N) * invN[dN] % N : N; iP = dP ? md(C, P) * invP[dP] % P : P; return iN * (P + 1) + iP; }
/* class index -> representative [[a,b],[c,d]] */
static void rep(i64 id, i64 *a, i64 *b, i64 *c, i64 *d){
  i64 iN = id / (P + 1), iP = id % (P + 1);
  if(iN < N && iP < P){ i64 u = (iN * EN + iP * EP) % M; *a = 1; *b = 0; *c = u; *d = 1; return; }
  i64 uN = iN < N ? iN : 1, vN = iN < N ? 1 : 0, uP = iP < P ? iP : 1, vP = iP < P ? 1 : 0;
  i64 eN = P * inv(P, N) % M, eP = N * inv(N, P) % M;
  i64 u = (i64)(((i128)uN * eN + (i128)uP * eP) % M), v = (i64)(((i128)vN * eN + (i128)vP * eP) % M);
  if(v == 0) v = M;
  for(;;){ i64 g = v, x = u; while(x){ i64 t = g % x; g = x; x = t; } if(g == 1) break; u += M; }
  /* a v - b u = 1 */
  i64 g = v, x = u, s0 = 1, s1 = 0, t0 = 0, t1 = 1;   /* s*v + t*u = g */
  while(x){ i64 q = g / x, r = g - q*x; g = x; x = r; i64 ns = s0 - q*s1; s0 = s1; s1 = ns; i64 nt = t0 - q*t1; t0 = t1; t1 = nt; }
  *a = s0; *b = -t0; *c = u; *d = v; }
static i64 S0;                                      /* sum_t t [t/p] */
static void entry(i64 id, uint16_t *m0, uint16_t *m1, int red){
  i64 a, b, c, d; rep(id, &a, &b, &c, &d);
  /* path R(0) = b/d -> R(oo) = a/c */
  i64 v0 = md((sym(a, c) - ALI2 * sym(P * a, c)) - (sym(b, d) - ALI2 * sym(P * b, d)), P);
  i64 acc = 0;
  if(!red){
    for(i64 t = 1; t < P; t++){
      i64 ty = (c == 0) ? 0 : sym(a + t * c, P * c);
      i64 tx = (b == 0 && d == 1) ? 0 : sym(b + t * d, P * d);   /* x = 0: sum_t t [t/p] = S0, subtracted below */
      acc = md(acc + t * md(ty - tx, P), P); }
    if(b == 0 && d == 1) acc = md(acc - S0, P);
    acc = acc * ALI1 % P; }
  *m0 = (uint16_t)v0; *m1 = (uint16_t)acc; }
static i64 L3(i64 x){ /* log(x^(p-1))/p mod p^3 */
  i128 q4 = (i128)P2 * P2; i128 w = 1, bb = md(x, (i64)q4); i64 e = P - 1;
  while(e){ if(e & 1) w = w * bb % q4; bb = bb * bb % q4; e >>= 1; }
  i128 pz = (w - 1 + q4) % q4, term = 1, tot = 0;
  for(int k = 1; k <= 4; k++){ term = term * pz % q4; i128 ik = inv(k, P2 * P) ; /* k < p */
    i128 tk = term / P; /* exact: term divisible by p */ tk = tk % (P2 * P) * ik % (P2 * P);
    tot = (k & 1) ? (tot + tk) % (P2 * P) : (tot - tk + P2 * P) % (P2 * P); }
  return (i64)tot; }
static void final_sum(uint16_t *m0, uint16_t *m1, i64 ap, double t0){
  i64 ig = inv(md(L3(1 + P), P2), P2), ia2 = ALI2 * ALI2 % P2, i2 = inv(2, P);
  i64 c[3] = {0, 0, 0}, mis = 0, nb = 0;
  for(i64 b = 1; b < P2; b++){ if(b % P == 0) continue; nb++;
    i64 hm = 0, km = 1, h = 1, k = 0, aj = 0, uu = P2, vv = b, mm0 = 0, mm1 = 0; int j = 0;
    for(;;){
      i64 nh = aj * h + hm, nk = aj * k + km; hm = h; km = k; h = nh; k = nk;
      i64 sg = (j % 2 == 0) ? -1 : 1, A = h, B = sg * hm, C = k, D = sg * km;
      i64 id = idx(C, D), ra, rb, rc, rd;
      i64 iN = id / (P + 1), iP = id % (P + 1);
      if(iN < N && iP < P){ ra = 1; rb = 0; rc = (iN * EN + iP * EP) % M; rd = 1; }
      else rep(id, &ra, &rb, &rc, &rd);
      i64 gA = md(md(A, P) * md(rd, P) - md(B, P) * md(rc, P), P), gB = md(-md(A, P) * md(rb, P) + md(B, P) * md(ra, P), P);
      mm0 += m0[id]; mm1 = md(mm1 + gA * gA % P * m1[id] - gA * gB % P * m0[id], P);
      if(vv == 0) break;
      aj = uu / vv; i64 r = uu - aj * vv; uu = vv; vv = r; j++; }
    if(!(h == b && k == P2)){ fprintf(stderr, "CF fail b=%lld\n", (long long)b); exit(7); }
    i64 mu0 = md(sym(b, P2) - ALI2 * md(sym(b, P), P2) % P2, P2);
    if(md(mm0 - mu0, P)) mis++;
    i64 sb = md(L3(b), P2) * ig % P2, ib = invP[b % P];
    i64 f1 = sb, f2 = (i64)((i128)sb * md(sb - 1, P2) % P2) * inv(2, P2) % P2, fp2 = md(2 * sb - 1, P) * i2 % P;
    i64 w = ib * mm1 % P;
    c[0] = (c[0] + ia2 * mu0) % P2;
    c[1] = (c[1] + ia2 * ((f1 * mu0 + P * w) % P2)) % P2;
    c[2] = (c[2] + ia2 * ((f2 * mu0 % P2 + P * (fp2 * w % P)) % P2)) % P2; }
  printf("PS1 %lld %lld %lld %lld %lld m0mismatch %lld nballs %lld secs %.1f\n", (long long)P, (long long)ap, (long long)c[0], (long long)c[1], (long long)c[2],
         (long long)mis, (long long)nb, (double)(clock() - t0) / CLOCKS_PER_SEC); }
int main(int argc, char **argv){
  if(argc < 4) return 2;
  FILE *f = fopen(argv[1], "r"); i64 Dt; if(!f || fscanf(f, "%lld %d", (long long*)&Dt, &N) != 2 || Dt != 1) return 3;
  for(int i = 0; i <= N; i++) if(fscanf(f, "%lld", (long long*)&phi[i]) != 1) return 4; fclose(f);
  for(int i = 1; i < N; i++) invN[i] = inv(i, N);
  P = atoll(argv[3]); P2 = P * P; M = N * P; invP = calloc(P, sizeof(i64)); for(i64 i = 1; i < P; i++) invP[i] = inv(i, P);
  i64 ap = ap_count(P); if(md(ap, P) == 0){ fprintf(stderr, "supersingular\n"); return 5; }
  i64 al = md(ap, P2); for(int it = 0; it < 6; it++) al = md(ap - P * inv(al, P2), P2);
  if(md((i64)((i128)al * al % P2) - ap * al + P, P2)){ fprintf(stderr, "alpha\n"); return 6; }
  ALI2 = inv(al, P2); ALI1 = ALI2 % P; EN = P * inv(P, N) % M; EP = N * inv(N, P) % M;
  S0 = 0; for(i64 t = 1; t < P; t++) S0 = (S0 + t * md(sym(t, P), P)) % P;
  i64 NC = (N + 1) * (P + 1); double t0 = clock();
  if(!strcmp(argv[2], "all")){ int red = argc > 4 && !strcmp(argv[4], "red");
    uint16_t *m0 = malloc(NC * 2), *m1 = malloc(NC * 2);
    for(i64 id = 0; id < NC; id++) entry(id, m0 + id, m1 + id, red);
    final_sum(m0, m1, ap, t0); return 0; }
  if(!strcmp(argv[2], "time")){ i64 U = atoll(argv[4]); uint16_t a, b;
    for(i64 id = 0; id < U; id++) entry(id, &a, &b, 0);
    printf("TIME p %lld entries %lld secs %.2f per_entry_ms %.4f total_classes %lld est_hours %.2f\n", (long long)P, (long long)U,
      (double)(clock() - t0) / CLOCKS_PER_SEC, 1000.0 * (clock() - t0) / CLOCKS_PER_SEC / U, (long long)NC,
      (double)(clock() - t0) / CLOCKS_PER_SEC / U * NC / 3600.0); return 0; }
  if(!strcmp(argv[2], "part")){ i64 K = atoll(argv[4]), k = atoll(argv[5]); char fn[4096];
    i64 lo = NC * k / K, hi = NC * (k + 1) / K; uint16_t *buf = malloc((hi - lo) * 4);
    printf("START part %lld/%lld p %lld ids [%lld,%lld)\n", (long long)k, (long long)K, (long long)P, (long long)lo, (long long)hi); fflush(stdout);
    for(i64 id = lo; id < hi; id++) entry(id, buf + 2*(id - lo), buf + 2*(id - lo) + 1, 0);
    snprintf(fn, sizeof fn, "%s/part_%lld.bin", argv[6], (long long)k); FILE *o = fopen(fn, "wb");
    if(!o || fwrite(buf, 4, hi - lo, o) != (size_t)(hi - lo)) return 8; fclose(o);
    printf("RESULT part %lld/%lld done secs %.1f\n", (long long)k, (long long)K, (double)(clock() - t0) / CLOCKS_PER_SEC); return 0; }
  if(!strcmp(argv[2], "final")){ i64 K = atoll(argv[4]); char fn[4096];
    uint16_t *m0 = malloc(NC * 2), *m1 = malloc(NC * 2);
    for(i64 k = 0; k < K; k++){ i64 lo = NC * k / K, hi = NC * (k + 1) / K; uint16_t *buf = malloc((hi - lo) * 4);
      snprintf(fn, sizeof fn, "%s/part_%lld.bin", argv[5], (long long)k); FILE *o = fopen(fn, "rb");
      if(!o || fread(buf, 4, hi - lo, o) != (size_t)(hi - lo)){ fprintf(stderr, "missing %s\n", fn); return 8; } fclose(o);
      for(i64 id = lo; id < hi; id++){ m0[id] = buf[2*(id - lo)]; m1[id] = buf[2*(id - lo) + 1]; } free(buf); }
    final_sum(m0, m1, ap, t0); return 0; }
  return 2; }
