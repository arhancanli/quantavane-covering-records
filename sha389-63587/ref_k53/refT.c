/* refT.c (REFEREE K-53, 18 Dec 2026; written by the referee, independent of b210_fast_H.c / b210_fast_G.c / sha389_A_table).
   T_j(p) = sum_{a in (Z/p^2)^x} [a/p^2]+ binom(s(a), j) mod p, s(a) == -q_p(a) (mod p), j = 0..3.
   [a/m]+ by the plain regular continued fraction of a/m (Manin's trick), one Manin symbol per partial quotient, table of 390
   values of PARI msfromell(E,1) plus symbol built by ref_table.py.  Usage: refT TABLE p [full]  (full=1: all a, no symmetry). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#define NN 389u
static int64_t tab[390]; static uint32_t invN[NN];
static uint64_t pw(uint64_t b, uint64_t e, uint64_t m){ uint64_t r = 1 % m; b %= m; while(e){ if(e&1) r = (unsigned __int128)r*b % m; b = (unsigned __int128)b*b % m; e >>= 1;} return r; }
int main(int argc, char **argv){
  FILE *f = fopen(argv[1], "r"); for(int i = 0; i < 390; i++) if(fscanf(f, "%lld", (long long*)&tab[i]) != 1) return 2; fclose(f);
  uint64_t p = strtoull(argv[2], 0, 10); int full = argc > 3 && atoi(argv[3]); uint64_t m = p*p;
  if(m >= (1ull<<32)) return 3;
  for(uint32_t d = 1; d < NN; d++) invN[d] = (uint32_t)pw(d, NN-2, NN);
  uint32_t *s0 = malloc(p*4), *iv = malloc(p*4), *B2 = malloc(p*4), *B3 = malloc(p*4);
  uint64_t i2 = pw(2, p-2, p), i6 = pw(6, p-2, p);
  for(uint64_t a0 = 1; a0 < p; a0++){ uint64_t t = pw(a0, p-1, m); uint64_t q = ((t + m - 1) % m) / p; s0[a0] = (uint32_t)((p - q % p) % p); iv[a0] = (uint32_t)pw(a0, p-2, p); }
  for(uint64_t s = 0; s < p; s++){ B2[s] = (uint32_t)(s * ((s + p - 1) % p) % p * i2 % p); B3[s] = (uint32_t)((uint64_t)B2[s] * ((s + p - 2) % p) % p * pw(3, p-2, p) % p); }
  (void)i6;
  uint64_t T0 = 0, T1 = 0, T2 = 0, T3 = 0; long long exact = 0; uint64_t top = full ? m - 1 : (m - 1) / 2;
  for(uint64_t a = 1; a <= top; a++){
    uint32_t a0 = (uint32_t)(a % p); if(!a0) continue;
    uint32_t r0 = (uint32_t)a, r1 = (uint32_t)m, q2 = 1, q1 = 0; int k = 0; int64_t sum = 0;
    for(;;){ uint32_t b = r0 / r1, rem = r0 - b * r1; uint32_t qk = (uint32_t)(((uint64_t)(b % NN) * q1 + q2) % NN);
      uint32_t c = (k & 1) ? qk : (NN - qk) % NN; uint32_t d = q1;
      sum += tab[d ? (c * invN[d]) % NN : 389];
      q2 = q1; q1 = qk; k++; if(!rem) break; r0 = r1; r1 = rem; }
    exact += sum; uint64_t vm = (uint64_t)(((sum % (int64_t)p) + (int64_t)p) % (int64_t)p);
    uint64_t t = a / p; uint64_t s = (s0[a0] + t * iv[a0]) % p;
    T0 = (T0 + vm) % p; T1 = (T1 + vm * s) % p; T2 = (T2 + vm * B2[s]) % p; T3 = (T3 + vm * B3[s]) % p; }
  if(!full){ T0 = 2*T0 % p; T1 = 2*T1 % p; T2 = 2*T2 % p; T3 = 2*T3 % p; exact *= 2; }
  printf("REFT p=%llu T=%llu %llu %llu %llu exactsum=%lld full=%d\n", (unsigned long long)p, (unsigned long long)T0, (unsigned long long)T1,
         (unsigned long long)T2, (unsigned long long)T3, exact, full);
  return 0; }
