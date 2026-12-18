/* b210_fast_G.c (BSD lane, full line, step B-II.10, 16 Dec 2026). Fast program G, written apart from F:
   T_j(p) = sum_{a in (Z/p^2)^x} [a/p^2]+ binom(s(a), j) (mod p), j = 0..3 (Theorem 1 of claims/2026-11-25-sha389-certificate.md).
   (1) ENUMERATION BY A GENERATOR: g a primitive root mod p^2, a = g^e (e = 0 .. p(p-1)/2 - 1 covers one of each +-a,
       since -1 = g^(p(p-1)/2)); s is a homomorphism (Z/p^2)^x -> Z/p, so s(g^e) == e s(g) (mod p): exact bucket sums
       C[e mod p] += [a/p^2]+, then T_j = 2 sum_r C[r] binom(r s(g), j) (mod p). No Fermat quotient per a.
   (2) Manin symbol by NEAREST-INTEGER continued fractions: r_k = b_k + eps_(k+1)/r_(k+1); state y_k = q_k/q_(k-1) in
       P^1(F_N), y_k = b_k + eps_k/y_(k-1), det_k = -eps_k det_(k-1), det_0 = -1, y_0 = oo; the k-th path
       {p_(k-1)/q_(k-1) -> p_k/q_k} has Manin symbol (q_k : det_k q_(k-1)), table index det_k y_k; k = 0 term (1:0).
   (3) LANES interleaved continued fractions with refill.  All products mod p^2 in 128 bits where needed.
   Table file: program A's format.  Usage: b210_fast_G TABLE theta p | b210_fast_G TABLE eval < "a m" lines     */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>
#ifndef LANES
#define LANES 4
#endif
typedef unsigned __int128 u128;
static uint32_t N; static int64_t D, tb[2000]; static uint32_t IV[2000];
static uint64_t ex(uint64_t b, uint64_t e, uint64_t m){ u128 r = 1, x = b % m; while(e){ if(e & 1) r = r * x % m; x = x * x % m; e >>= 1; } return (uint64_t)(r % m); }
static inline uint32_t yn(uint32_t y, uint64_t b, int eps){       /* b + eps/y in P^1(F_N); N = oo */
  uint32_t bm = b < N ? (uint32_t)b : (uint32_t)(b % N);
  if(y == N) return bm; if(y == 0) return N;
  uint32_t e = eps > 0 ? IV[y] : N - IV[y]; uint32_t z = bm + e; return z >= N ? z - N : z; }
static inline uint32_t ix(uint32_t y, int det){ return y == N ? N : (det > 0 ? y : (y ? N - y : 0)); }
static int64_t symG(uint64_t a, uint64_t m){
  int64_t s = tb[N]; uint64_t num = m, den; int eps, det = -1; uint32_t y = N;
  if(2 * a > m){ eps = -1; den = m - a; } else { eps = 1; den = a; }
  for(;;){ uint64_t b = (2 * num + den) / (2 * den); int64_t rem = (int64_t)num - (int64_t)(b * den);
    y = yn(y, b, eps); det = -eps * det; s += tb[ix(y, det)];
    if(rem == 0) break; eps = rem > 0 ? 1 : -1; num = den; den = (uint64_t)(rem > 0 ? rem : -rem); }
  return s; }
static int isprimroot(uint64_t g, uint64_t p){ uint64_t n = p - 1, q;
  for(q = 2; q * q <= n; q++) if(n % q == 0){ if(ex(g, (p - 1) / q, p) == 1) return 0; while(n % q == 0) n /= q; }
  if(n > 1 && ex(g, (p - 1) / n, p) == 1) return 0; return 1; }
int main(int argc, char **argv){
  if(argc < 3){ fprintf(stderr, "usage\n"); return 2; }
  FILE *f = fopen(argv[1], "r"); if(!f || fscanf(f, "%lld %u", (long long *)&D, &N) != 2 || N >= 1999) return 3;
  for(uint32_t i = 0; i <= N; i++) if(fscanf(f, "%lld", (long long *)&tb[i]) != 1) return 4; fclose(f);
  for(uint32_t i = 1; i < N; i++) IV[i] = (uint32_t)ex(i, N - 2, N);
  if(argv[2][0] == 'e'){ unsigned long long a, m; while(scanf("%llu %llu", &a, &m) == 2) printf("%lld\n", (long long)symG(a, m)); return 0; }
  if(argc < 4) return 2;
  uint64_t p = strtoull(argv[3], 0, 10), m = p * p; clock_t c0 = clock();
  if(p < 5 || p > 3000000){ printf("ERROR p out of range\n"); return 5; }
  if(D % (int64_t)p == 0){ printf("ERROR D divisible by p\n"); return 5; }
  uint64_t g = 2; while(!isprimroot(g, p)) g++;
  if(ex(g, p - 1, m) == 1) g += p;                                   /* now g generates (Z/p^2)^x */
  uint64_t qg = (ex(g, p - 1, m) - 1) / p % p, sg = (p - qg) % p;
  int64_t *C = calloc(p, sizeof(int64_t)); if(!C) return 6;
  uint64_t E = p * (p - 1) / 2, ne = 0, cur = 1; long long exact = 0; int wide = (u128)g * m >= ((u128)1 << 63);
  uint64_t NUM[LANES], DEN[LANES], RE[LANES]; int EPS[LANES], DET[LANES]; uint32_t Y[LANES]; int64_t S[LANES]; int on[LANES]; int act = 0;
#define LOAD(l) { uint64_t a_ = cur; RE[l] = ne % p; ne++; cur = wide ? (uint64_t)((u128)cur * g % m) : cur * g % m; \
    NUM[l] = m; if(2 * a_ > m){ EPS[l] = -1; DEN[l] = m - a_; } else { EPS[l] = 1; DEN[l] = a_; } \
    DET[l] = -1; Y[l] = N; S[l] = tb[N]; on[l] = 1; act++; }
  for(int l = 0; l < LANES; l++){ on[l] = 0; DEN[l] = 1; if(ne < E) LOAD(l) }
  while(act){
    for(int l = 0; l < LANES; l++){
      if(!on[l]) continue;
      uint64_t b = (2 * NUM[l] + DEN[l]) / (2 * DEN[l]); int64_t rem = (int64_t)NUM[l] - (int64_t)(b * DEN[l]);
      Y[l] = yn(Y[l], b, EPS[l]); DET[l] = -EPS[l] * DET[l]; S[l] += tb[ix(Y[l], DET[l])];
      if(rem){ EPS[l] = rem > 0 ? 1 : -1; NUM[l] = DEN[l]; DEN[l] = (uint64_t)(rem > 0 ? rem : -rem); }
      else { C[RE[l]] += S[l]; exact += S[l]; on[l] = 0; act--; if(ne < E) LOAD(l) } } }
  uint64_t T[4] = {0, 0, 0, 0}, h2 = ex(2, p - 2, p), h3 = ex(3, p - 2, p);
  for(uint64_t r = 0; r < p; r++){ if(!C[r]) continue;
    uint64_t c = (uint64_t)(((C[r] % (int64_t)p) + (int64_t)p) % (int64_t)p), s = r * sg % p;
    uint64_t b1 = s, b2 = s * ((s + p - 1) % p) % p * h2 % p, b3 = b2 * ((s + p - 2) % p) % p * h3 % p;
    T[0] = (T[0] + c) % p; T[1] = (T[1] + c * b1) % p; T[2] = (T[2] + c * b2) % p; T[3] = (T[3] + c * b3) % p; }
  uint64_t iD = ex((uint64_t)(((D % (int64_t)p) + (int64_t)p) % (int64_t)p), p - 2, p);
  for(int j = 0; j < 4; j++) T[j] = 2 * T[j] % p * iD % p;
  printf("%llu %llu %llu %llu %llu %lld %.2f\n", (unsigned long long)p, (unsigned long long)T[0], (unsigned long long)T[1],
    (unsigned long long)T[2], (unsigned long long)T[3], 2 * exact, (double)(clock() - c0) / CLOCKS_PER_SEC); free(C); return 0; }
