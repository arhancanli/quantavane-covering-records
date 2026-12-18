/* b210_fast_H.c (BSD lane, full line, step B-II.10, 16 Dec 2026). Fast program H: PREFIX-TREE (Farey) sharing.
   T_j(p) = sum_{a in (Z/p^2)^x} [a/p^2]+ binom(s(a), j) (mod p), j = 0..3 (Theorem 1, claims/2026-11-25-sha389-certificate.md).
   Idea: neighbouring fractions a/m share the first half of their regular continued fractions. DFS over CF prefixes
   [0; b_1..b_k] with convergent denominators q_k < Q (b_1 >= 2: exactly the half range a < m/2); at a node with
   b* = least admissible b with b q_k + q_(k-1) >= Q, the LEAF {x = [0; b_1..b_k, r], r >= b*} contains exactly the
   a/m with  m = q_k U + q_(k-1) V,  a = p_k U + p_(k-1) V,  U >= b* V >= 1  (unimodularity of the convergent matrix),
   V == m * (-(-1)^k p_k) (mod q_k).  The Manin-symbol sum of a/m = (prefix sum, shared) + (regular-CF continuation of
   U/V from the node's P^1(F_N) state x_k = q_k/q_(k-1), parity k), the same state machine as program F.
   s(a) = s0(a mod p) + (a div p) / (a mod p) (mod p) from two tables of size p; exact buckets C[s] += [a/m]+.
   Usage: b210_fast_H TABLE theta p [Q] -> "p T0 T1 T2 T3 exactsum secs" (default Q = p/4).                          */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>
#ifndef LANES
#define LANES 4
#endif
typedef unsigned __int128 u128;
static uint32_t N; static int64_t D, phi[2000], PH[2][2000]; static uint32_t INV[2000];
static uint64_t p, m, Q; static double pinv; static int64_t *C; static uint32_t *S0t, *I0t; static long long exact = 0, njobs = 0, nnodes = 0;
static uint64_t pw(uint64_t b, uint64_t e, uint64_t mo){ u128 r = 1 % mo, x = b % mo; while(e){ if(e & 1) r = r * x % mo; x = x * x % mo; e >>= 1; } return (uint64_t)r; }
static inline uint32_t nx(uint32_t x, uint64_t t){ uint32_t tm = t < N ? (uint32_t)t : (uint32_t)(t % N), iv = INV[x], y = tm + iv;
  y = y >= N ? y - N : y; return iv == N ? N : y; }
#ifdef FPDIV                       /* floor(u/v) from a double quotient, corrected by +-1 (u, v < 2^53, error < 1) */
#define DIVQ(u_, v_) uint64_t t = (uint64_t)((double)(u_) / (double)(v_)); int64_t r_ = (int64_t)((u_) - t * (v_)); \
  if(r_ < 0){ t--; r_ += (int64_t)(v_); } else if(r_ >= (int64_t)(v_)){ t++; r_ -= (int64_t)(v_); } uint64_t r = (uint64_t)r_;
#elif defined(DIV32)                /* 32-bit divide when the dividend fits (exact; same quotient) */
#define DIVQ(u_, v_) uint64_t t = ((u_) >> 32) ? (u_) / (v_) : (uint64_t)((uint32_t)(u_) / (uint32_t)(v_)), r = (u_) - t * (v_);
#else
#define DIVQ(u_, v_) uint64_t t = (u_) / (v_), r = (u_) - t * (v_);
#endif
typedef struct { uint64_t u, v; int64_t acc; uint32_t x, k, s; } job;
#define BUF 4096
static job JB[BUF]; static int nb = 0;
#ifdef LOCKSTEP                    /* branchless lock-step lanes kept in registers; a finished lane idles (divides by 1) */
#define LD(l) uint64_t u##l = 1, v##l = 0; uint32_t x##l = N, k##l = 0; int64_t s##l = 0; \
  if(b0 + l < nb){ job *J = &JB[b0 + l]; u##l = J->u; v##l = J->v; x##l = J->x; k##l = J->k; s##l = J->acc; }
#define ST(l) { uint64_t on_ = v##l != 0, vv_ = on_ ? v##l : 1, t_ = u##l / vv_, r_ = u##l - t_ * vv_; uint32_t xn_ = nx(x##l, t_); \
  u##l = on_ ? v##l : u##l; v##l = on_ ? r_ : 0; x##l = on_ ? xn_ : x##l; k##l ^= (uint32_t)on_; s##l += on_ ? PH[k##l][x##l] : 0; }
#define FIN(l) if(b0 + l < nb){ C[JB[b0 + l].s] += s##l; exact += s##l; }
static void flush(void){
  for(int b0 = 0; b0 < nb; b0 += LOCKSTEP){
#if LOCKSTEP == 8
    LD(0) LD(1) LD(2) LD(3) LD(4) LD(5) LD(6) LD(7)
    while(v0 | v1 | v2 | v3 | v4 | v5 | v6 | v7){ ST(0) ST(1) ST(2) ST(3) ST(4) ST(5) ST(6) ST(7) }
    FIN(0) FIN(1) FIN(2) FIN(3) FIN(4) FIN(5) FIN(6) FIN(7)
#else
    LD(0) LD(1) LD(2) LD(3)
    while(v0 | v1 | v2 | v3){ ST(0) ST(1) ST(2) ST(3) }
    FIN(0) FIN(1) FIN(2) FIN(3)
#endif
  }
  njobs += nb; nb = 0; }
#else
static void flush(void){
  uint64_t U[LANES], V[LANES]; uint32_t X[LANES], K[LANES], SI[LANES]; int64_t SS[LANES]; int on[LANES]; int nj = 0, act = 0;
  for(int l = 0; l < LANES; l++){ on[l] = 0; V[l] = 0;
    if(nj < nb){ job *J = &JB[nj++]; U[l] = J->u; V[l] = J->v; X[l] = J->x; K[l] = J->k; SS[l] = J->acc; SI[l] = J->s; on[l] = 1; act++; } }
  while(act){
    for(int l = 0; l < LANES; l++){
      if(V[l]){ DIVQ(U[l], V[l]) U[l] = V[l]; V[l] = r; X[l] = nx(X[l], t); K[l] ^= 1; SS[l] += PH[K[l]][X[l]]; }
      else if(on[l]){ C[SI[l]] += SS[l]; exact += SS[l];
        if(nj < nb){ job *J = &JB[nj++]; U[l] = J->u; V[l] = J->v; X[l] = J->x; K[l] = J->k; SS[l] = J->acc; SI[l] = J->s; }
        else { on[l] = 0; act--; } } } }
  njobs += nb; nb = 0; }
#endif
static void leaf(uint64_t pk1, uint64_t qk1, uint64_t pk, uint64_t qk, uint32_t x, uint32_t k, int64_t acc, uint64_t bs){
  uint64_t Vmax = m / (bs * qk + qk1); if(Vmax == 0) return;
  uint64_t V0;                                                           /* V == m * q_(k-1)^(-1) (mod q_k), q_(k-1)^(-1) == -(-1)^k p_k */
  if(qk == 1) V0 = 1;
  else { uint64_t iq = (k & 1) ? pk % qk : (qk - pk % qk) % qk; V0 = (uint64_t)((u128)(m % qk) * iq % qk); if(V0 == 0) V0 = qk; }
  uint64_t U = (m - qk1 * V0) / qk, a = pk * U + pk1 * V0, a0 = a % p, j = a / p;     /* a moves by (-1)^k per V step */
  for(uint64_t V = V0; V <= Vmax; V += qk, U -= qk1){
    if(V != V0){ if(k & 1){ if(a0 == 0){ a0 = p - 1; j--; } else a0--; } else { if(++a0 == p){ a0 = 0; j++; } } }
    if(a0 == 0) continue;
    uint64_t xs = S0t[a0] + j * I0t[a0], qd = (uint64_t)((double)xs * pinv); int64_t s = (int64_t)(xs - qd * p);
    while(s < 0) s += (int64_t)p; while(s >= (int64_t)p) s -= (int64_t)p;
    job *J = &JB[nb++]; J->u = U; J->v = V; J->x = x; J->k = k & 1; J->acc = acc; J->s = (uint32_t)s;
    if(nb == BUF) flush(); } }
static void dfs(uint64_t pk1, uint64_t qk1, uint64_t pk, uint64_t qk, uint32_t x, uint32_t k, int64_t acc){
  nnodes++; uint64_t bmin = k == 0 ? 2 : 1, bs = qk1 >= Q ? 1 : (Q - qk1 + qk - 1) / qk; if(bs < bmin) bs = bmin;
  for(uint64_t b = bmin; b < bs; b++){ uint32_t x2 = nx(x, b); dfs(pk, qk, b * pk + pk1, b * qk + qk1, x2, k + 1, acc + PH[(k + 1) & 1][x2]); }
  leaf(pk1, qk1, pk, qk, x, k, acc, bs); }
int main(int argc, char **argv){
  if(argc < 4){ fprintf(stderr, "usage: H TABLE theta p [Q]\n"); return 2; }
  FILE *f = fopen(argv[1], "r"); if(!f || fscanf(f, "%lld %u", (long long *)&D, &N) != 2 || N >= 1999) return 3;
  for(uint32_t i = 0; i <= N; i++) if(fscanf(f, "%lld", (long long *)&phi[i]) != 1) return 4; fclose(f);
  for(uint32_t x = 1; x < N; x++) INV[x] = (uint32_t)pw(x, N - 2, N); INV[0] = N; INV[N] = 0;
  for(uint32_t x = 0; x < N; x++){ PH[1][x] = phi[x]; PH[0][x] = phi[(N - x) % N]; } PH[0][N] = PH[1][N] = phi[N];
  p = strtoull(argv[3], 0, 10); m = p * p; clock_t c0 = clock();
  if(p < 5 || p > 3000000){ printf("ERROR p out of range\n"); return 5; }
  if(D % (int64_t)p == 0){ printf("ERROR D divisible by p\n"); return 5; }
  pinv = 1.0 / (double)p; Q = argc > 4 ? strtoull(argv[4], 0, 10) : p / 4; if(Q < 2) Q = 2;
  C = calloc(p, sizeof(int64_t)); S0t = calloc(p, sizeof(uint32_t)); I0t = calloc(p, sizeof(uint32_t)); if(!C || !S0t || !I0t) return 6;
  for(uint64_t a0 = 1; a0 < p; a0++){ uint64_t q0 = (pw(a0, p - 1, m) + m - 1) % m / p % p; S0t[a0] = (uint32_t)((p - q0) % p); I0t[a0] = (uint32_t)pw(a0, p - 2, p); }
  dfs(1, 0, 0, 1, N, 0, phi[N]); flush();
  uint64_t T[4] = {0, 0, 0, 0}, h2 = pw(2, p - 2, p), h6 = pw(6, p - 2, p);
  for(uint64_t s = 0; s < p; s++){ if(!C[s]) continue; uint64_t c = (uint64_t)(((C[s] % (int64_t)p) + (int64_t)p) % (int64_t)p);
    uint64_t b2 = s * ((s + p - 1) % p) % p * h2 % p, b3 = s * ((s + p - 1) % p) % p * ((s + p - 2) % p) % p * h6 % p;
    T[0] = (T[0] + c) % p; T[1] = (T[1] + c * s) % p; T[2] = (T[2] + c * b2) % p; T[3] = (T[3] + c * b3) % p; }
  uint64_t iD = pw((uint64_t)(((D % (int64_t)p) + (int64_t)p) % (int64_t)p), p - 2, p);
  for(int i = 0; i < 4; i++) T[i] = 2 * T[i] % p * iD % p;
  if((unsigned long long)njobs != (p - 1) * p / 2){ printf("ERROR count %lld != p(p-1)/2\n", njobs); return 7; }
  printf("%llu %llu %llu %llu %llu %lld %.2f\n", (unsigned long long)p, (unsigned long long)T[0], (unsigned long long)T[1],
    (unsigned long long)T[2], (unsigned long long)T[3], 2 * exact, (double)(clock() - c0) / CLOCKS_PER_SEC);
  fprintf(stderr, "H p=%llu Q=%llu nodes=%lld jobs=%lld\n", (unsigned long long)p, (unsigned long long)Q, nnodes, njobs); return 0; }
