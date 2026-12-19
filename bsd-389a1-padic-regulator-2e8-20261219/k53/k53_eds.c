/* k53_eds.c (D1 BSD K-53, 18 Dec 2026). Program A of the K-53 census for E = 389a1: y^2 + y = x^3 + x^2 - 2x.
 * stdin: lines "p a_p" (p >= 5, p != 389). stdout: one line per prime:
 *   "p a_p kind h1 h2 h3 D T1sq T2sq T1T2 qv ew1 ew2 ew3"
 * kind: O = ordinary non-anomalous, S = supersingular (a_p = 0), A = anomalous (a_p == 1 mod p).
 * Method (Lemma FQ, claims/2026-11-26-g4-sha389-fq-regulator.md, refereed 26 Nov): m = #E(F_p) = p + 1 - a_p,
 * psi_{m-1}, psi_m, psi_{m+1} of P mod p^2 by the elliptic-divisibility-sequence ladder (8-term blocks),
 * h(P) = q_p(-psi_{m-1} psi_{m+1}) / (2 m^2) mod p   (q_p = Fermat quotient), H12 = (h3 - h1 - h2)/2,
 * D = h1 h2 - H12^2 mod p.  Local classes (Lemma LOC): T^2 = (psi_m/p)^2 / (-psi_{m-1}psi_{m+1}) mod p (x t^2 = 1 mod p^2),
 * ew_i = 1 iff p^2 | psi_m(P_i) (P_i in p E(Q_p)).  T1T2 = (T3^2 - T1^2 - T2^2)/2.
 * INVENT-A test value qv = h1 T2^2 - 2 H12 T1T2 + h2 T1^2 (the height on the local-divisibility line).
 * P1 = (-1,1), P2 = (0,0), P3 = P1 + P2 = (1,0).  psi_2 = 3,1,1; psi_3 = -19,-3,-5; psi_4 = -129,11,-31. */
#include <stdio.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef uint64_t u64; typedef int64_t i64;
static u64 M, P;
static inline u64 mm(u64 a, u64 b) { return (u64)((u128)a * b % M); }
static inline u64 ad(u64 a, u64 b) { u64 s = a + b; return s >= M ? s - M : s; }
static inline u64 sb(u64 a, u64 b) { return a >= b ? a - b : a + M - b; }
static u64 red(i64 a, u64 mod) { i64 r = a % (i64)mod; return (u64)(r < 0 ? r + (i64)mod : r); }
static u64 pw(u64 a, u64 e, u64 mod) { u128 r = 1, b = a % mod; while (e) { if (e & 1) r = r * b % mod; b = b * b % mod; e >>= 1; } return (u64)r; }
static u64 inv(u64 a, u64 mod) { i64 t = 0, nt = 1, r = (i64)mod, nr = (i64)(a % mod);
  while (nr) { i64 q = r / nr, x = t - q * nt; t = nt; nt = x; x = r - q * nr; r = nr; nr = x; }
  return r == 1 ? red(t, mod) : 0; }
static u64 IW2;
static inline u64 W2n(const u64 *w, int d) { /* W(2n), n = k + d, w[j] = W(k - 3 + j) */
  const u64 *c = w + d + 3;
  u64 t = sb(mm(c[2], mm(c[-1], c[-1])), mm(c[-2], mm(c[1], c[1])));
  return mm(mm(c[0], t), IW2); }
static inline u64 W2n1(const u64 *w, int d) {
  const u64 *c = w + d + 3;
  return sb(mm(c[2], mm(c[0], mm(c[0], c[0]))), mm(c[-1], mm(c[1], mm(c[1], c[1])))); }
static void ladder(i64 w2, i64 w3, i64 w4, u64 m, u64 *out3) {
  u64 w[8], nw[8], A[5], B[4];
  u64 W2 = red(w2, M), W3 = red(w3, M), W4 = red(w4, M);
  IW2 = inv(W2, M);
  u64 W5 = sb(mm(W4, mm(W2, mm(W2, W2))), mm(W3, mm(W3, W3)));
  w[0] = sb(0, W2); w[1] = M - 1; w[2] = 0; w[3] = 1; w[4] = W2; w[5] = W3; w[6] = W4; w[7] = W5;
  int top = 63; while (!((m >> top) & 1)) top--;
  for (int b = top - 1; b >= 0; b--) {
    for (int s = -2; s <= 2; s++) A[s + 2] = W2n1(w, s);
    for (int s = -1; s <= 2; s++) B[s + 1] = W2n(w, s);
    if ((m >> b) & 1) { u64 t[8] = {B[0], A[1], B[1], A[2], B[2], A[3], B[3], A[4]}; for (int j = 0; j < 8; j++) nw[j] = t[j]; }
    else { u64 t[8] = {A[0], B[0], A[1], B[1], A[2], B[2], A[3], B[3]}; for (int j = 0; j < 8; j++) nw[j] = t[j]; }
    for (int j = 0; j < 8; j++) w[j] = nw[j];
  }
  out3[0] = w[2]; out3[1] = w[3]; out3[2] = w[4];
}
int main(void) {
  static const i64 PS2[3] = {3, 1, 1}, PS3[3] = {-19, -3, -5}, PS4[3] = {-129, 11, -31};
  long long pp, ap;
  while (scanf("%lld %lld", &pp, &ap) == 2) {
    P = (u64)pp; M = P * P;
    i64 mi = pp + 1 - ap; u64 m = (u64)mi;
    char kind = (ap == 0) ? 'S' : (red(ap - 1, P) == 0 ? 'A' : 'O');
    if (kind == 'A') { printf("%lld %lld A\n", pp, ap); continue; }
    u64 h[3], tsq[3]; int ew[3];
    u64 i2m2 = inv(mm(2 % M, mm(m % M, m % M)) % P, P);
    for (int i = 0; i < 3; i++) {
      u64 o[3]; ladder(PS2[i], PS3[i], PS4[i], m, o);
      if (o[1] % P) { printf("%lld %lld %c ERR psi_m_not_0_mod_p point=%d\n", pp, ap, kind, i + 1); h[i] = 0; tsq[i] = 0; ew[i] = -1; continue; }
      u64 phi = sb(0, mm(o[0], o[2]));                       /* phi_m = -psi_{m-1} psi_{m+1} mod p^2 */
      u64 q = (sb(pw(phi, P - 1, M), 1) / P) % P;            /* Fermat quotient */
      h[i] = (u64)((u128)q * i2m2 % P);
      u64 s = (o[1] / P) % P; ew[i] = (s == 0);
      tsq[i] = (u64)((u128)s * s % P * inv(phi % P, P) % P);
    }
    u64 i2 = (P + 1) / 2;
    u64 H12 = (u64)((u128)((h[2] + 2 * P - h[0] - h[1]) % P) * i2 % P);
    u64 D = (u64)(((u128)h[0] * h[1] + (u128)(P - H12) * H12) % P);
    u64 t12 = (u64)((u128)((tsq[2] + 2 * P - tsq[0] - tsq[1]) % P) * i2 % P);
    u64 qv = (u64)(((u128)h[0] * tsq[1] + (u128)h[1] * tsq[0] + (u128)(2 * P - 2 * H12 % P) % P * t12) % P);
    printf("%lld %lld %c %llu %llu %llu %llu %llu %llu %llu %llu %d %d %d\n", pp, ap, kind,
           (unsigned long long)h[0], (unsigned long long)h[1], (unsigned long long)h[2], (unsigned long long)D,
           (unsigned long long)tsq[0], (unsigned long long)tsq[1], (unsigned long long)t12, (unsigned long long)qv, ew[0], ew[1], ew[2]);
  }
  return 0;
}
