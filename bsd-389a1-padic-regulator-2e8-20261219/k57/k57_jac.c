/* k57_jac.c (D1 BSD K-57, 19 Dec 2026). PROGRAM 2 of the regulator-Wieferich census for E = 389a1: y^2 + y = x^3 + x^2 - 2x.
 * Written from scratch; shares no code with k53_eds.c (Program 1, EDS 8-term blocks) and does not call PARI.
 * Different algorithm at both stages:
 *  (i) a_p by baby-step giant-step on E(F_p) in the Hasse interval (killing P1 AND P2), not PARI ellap;
 * (ii) canonical division values psi_n(P) mod p^2 by an AFFINE group-law ladder on pairs (kP, (k+1)P) mod p^2,
 *      carrying psi_k, psi_{k+1} through the two classical identities
 *         psi_{2k} = psi_k^4 * (2 y(kP) + a1 x(kP) + a3)              (psi_{2k}/psi_k^4 = psi_2 o [k])
 *         x((k+1)P) - x(kP) = - psi_{2k+1} psi_1 / (psi_k^2 psi_{k+1}^2) (Silverman AEC Ex. 3.7)
 *      (no elliptic-divisibility recurrence is used). Signs are irrelevant: q_p(-1) = 0.
 * Height (Lemma FQ, refereed 26 Nov): m = p + 1 - a_p, N = -psi_{m-1} psi_{m+1}, h = q_p(N) / (2 m^2) mod p,
 *   H12 = (h3 - h1 - h2)/2, D = h1 h2 - H12^2 mod p.  P1 = (-1,1), P2 = (0,0), P3 = P1 + P2 = (1,0).
 * Modes:  k57_jac list            stdin: primes (one per line); stdout "p a_p kind h1 h2 h3 D"
 *         k57_jac census LO HI S  all primes LO < p <= HI; prints zeros, counts; every S-th ordinary prime -> stdout "SAMPLE ..."
 * RED: env K57_RED=1 multiplies the initial psi_2 of P2 by 2 (must change D at almost every prime). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128; typedef uint64_t u64; typedef int64_t i64;

static int RED = 0;
static u64 isqrt64(u64 n) { u64 r = 0; for (u64 b = (u64)1 << 31; b; b >>= 1) { u64 t = r | b; if ((u128)t * t <= n) r = t; } return r; }
static u64 invmod_small(u64 a, u64 p) { /* p < 2^62, gcd 1 assumed, returns 0 if not invertible */
  i64 t = 0, nt = 1, r = (i64)p, nr = (i64)(a % p);
  while (nr) { i64 q = r / nr, x = t - q * nt; t = nt; nt = x; x = r - q * nr; r = nr; nr = x; }
  if (r != 1) return 0; return (u64)(t < 0 ? t + (i64)p : t); }

/* ---------------- stage (i): E(F_p), p < 2^31, plain u64 ---------------- */
static u64 PP;
typedef struct { u64 x, y; int inf; } Pt;
static inline u64 mp(u64 a, u64 b) { return a * b % PP; }
static inline u64 ap_(u64 a, u64 b) { return (a + b) % PP; }
static inline u64 sp_(u64 a, u64 b) { return (a + PP - b) % PP; }
static int BADINV;
static Pt eadd(Pt A, Pt B) {
  if (A.inf) return B; if (B.inf) return A;
  u64 num, den;
  if (A.x == B.x) {
    if ((A.y + B.y + 1) % PP == 0) { Pt O = {0, 0, 1}; return O; }
    num = sp_(ap_(mp(3, mp(A.x, A.x)), mp(2, A.x)), 2 % PP); den = (2 * A.y + 1) % PP;
  } else { num = sp_(B.y, A.y); den = sp_(B.x, A.x); }
  u64 iv = invmod_small(den, PP); if (!iv) { BADINV = 1; Pt O = {0, 0, 1}; return O; }
  u64 l = mp(num, iv);
  u64 x3 = sp_(sp_(sp_(mp(l, l), 1), A.x), B.x);
  u64 y3 = sp_(sp_(mp(l, sp_(A.x, x3)), A.y), 1);
  Pt R = {x3, y3, 0}; return R; }
static Pt emul(Pt A, u64 n) { Pt R = {0, 0, 1}; while (n) { if (n & 1) R = eadd(R, A); A = eadd(A, A); n >>= 1; } return R; }
static Pt eneg(Pt A) { if (A.inf) return A; Pt R = {A.x, (2 * PP - A.y - 1) % PP, 0}; return R; }

#define HS 4096
static u64 hx[HS]; static int hj[HS]; static u64 hy[HS];
/* returns number of candidates written into cand[] (a values with (p+1-a)P1 = (p+1-a)P2 = O, |a| <= 2 sqrt p) ; -1 on trouble */
static int ap_bsgs(u64 p, i64 *cand) {
  PP = p; BADINV = 0;
  u64 A = isqrt64(4 * p); /* |a| <= 2 sqrt p  <=>  a^2 <= 4p */
  u64 H = isqrt64(A) + 2, W = 2 * H;
  Pt Q = {p - 1, 1 % p, 0}, Q2 = {0, 0, 0};
  for (int i = 0; i < HS; i++) hj[i] = 0;
  Pt J = {0, 0, 1};
  for (u64 j = 1; j <= H; j++) {
    J = eadd(J, Q); if (J.inf || (2 * J.y + 1) % p == 0) return -1;               /* tiny order: caller falls back */
    u64 h = (J.x * 2654435761u) & (HS - 1);
    while (hj[h]) { if (hx[h] == J.x) return -1; h = (h + 1) & (HS - 1); }
    hx[h] = J.x; hy[h] = J.y; hj[h] = (int)j; }
  Pt S = emul(Q, p + 1 + A), G = eneg(emul(Q, W));
  int nc = 0;
  u64 gmax = (2 * A) / W + 2;
  for (u64 g = 0; g <= gmax; g++) {
    i64 ilist[2]; int ni = 0;
    if (S.inf) ilist[ni++] = (i64)(g * W);
    else { u64 h = (S.x * 2654435761u) & (HS - 1);
      while (hj[h]) { if (hx[h] == S.x) { i64 j = hj[h]; ilist[ni++] = (hy[h] == S.y) ? (i64)(g * W) + j : (i64)(g * W) - j; break; } h = (h + 1) & (HS - 1); } }
    for (int t = 0; t < ni; t++) {
      i64 a = ilist[t] - (i64)A;
      if (a < -(i64)A || a > (i64)A) continue;
      int dup = 0; for (int u = 0; u < nc; u++) if (cand[u] == a) dup = 1;
      if (dup) continue;
      u64 mm = (u64)((i64)p + 1 - a);
      if (!emul(Q, mm).inf || !emul(Q2, mm).inf) continue;
      if (nc < 64) cand[nc++] = a; }
    S = eadd(S, G); }
  if (BADINV) return -1;
  return nc; }

/* ---------------- stage (ii): affine ladder mod p^2 with canonical psi ---------------- */
static u64 M2, MP;
static inline u64 mm2(u64 a, u64 b) { return (u64)((u128)a * b % M2); }
static inline u64 ad2(u64 a, u64 b) { u64 s = a + b; return s >= M2 ? s - M2 : s; }
static inline u64 sb2(u64 a, u64 b) { return a >= b ? a - b : a + M2 - b; }
static int NONUNIT;
static u64 inv2(u64 a) { u64 x = invmod_small(a % MP, MP); if (!x) { NONUNIT = 1; return 0; }
  /* Hensel: x <- x (2 - a x) mod p^2 */ return mm2(x, sb2(2 % M2, mm2(a, x))); }
static u64 r2(i64 v) { i64 r = v % (i64)M2; return (u64)(r < 0 ? r + (i64)M2 : r); }
typedef struct { u64 x, y; } AP;
static AP adbl(AP A) { u64 num = sb2(ad2(mm2(3, mm2(A.x, A.x)), mm2(2, A.x)), 2), den = ad2(mm2(2, A.y), 1);
  u64 l = mm2(num, inv2(den)); u64 x3 = sb2(sb2(sb2(mm2(l, l), 1), A.x), A.x);
  AP R = {x3, sb2(sb2(mm2(l, sb2(A.x, x3)), A.y), 1)}; return R; }
static AP aadd(AP A, AP B) { u64 l = mm2(sb2(B.y, A.y), inv2(sb2(B.x, A.x)));
  u64 x3 = sb2(sb2(sb2(mm2(l, l), 1), A.x), B.x);
  AP R = {x3, sb2(sb2(mm2(l, sb2(A.x, x3)), A.y), 1)}; return R; }
static inline u64 psi2at(AP A) { return ad2(mm2(2, A.y), 1); }      /* 2y + a1 x + a3, a1 = 0, a3 = 1 */
static inline u64 sq(u64 a) { return mm2(a, a); }

/* returns N = -psi_{m-1} psi_{m+1} mod p^2 ; *pm = psi_m mod p^2 */
static u64 Nval(i64 x0, i64 y0, i64 psi2_0, u64 m, u64 *pm) {
  u64 k = (m - 1) / 2;
  AP P = {r2(x0), r2(y0)}; AP A = P, B = adbl(P);
  u64 pa = 1, pb = r2(psi2_0);
  int top = 63; while (!((k >> top) & 1)) top--;
  for (int i = top - 1; i >= 0; i--) {
    u64 d = sb2(B.x, A.x), mix = mm2(sb2(0, mm2(sq(pa), sq(pb))), d);   /* psi_{2k+1} */
    if ((k >> i) & 1) { u64 nb = mm2(sq(sq(pb)), psi2at(B)); AP nA = aadd(A, B), nB = adbl(B); A = nA; B = nB; pa = mix; pb = nb; }
    else { u64 na = mm2(sq(sq(pa)), psi2at(A)); AP nB = aadd(A, B), nA = adbl(A); A = nA; B = nB; pa = na; pb = mix; } }
  u64 lo, mid, hi;
  u64 mix = mm2(sb2(0, mm2(sq(pa), sq(pb))), sb2(B.x, A.x));
  if (m - 1 == 2 * k) { lo = mm2(sq(sq(pa)), psi2at(A)); mid = mix; hi = mm2(sq(sq(pb)), psi2at(B)); }
  else { lo = mix; mid = mm2(sq(sq(pb)), psi2at(B));
    AP C = aadd(B, P);                                                       /* (k+2)P */
    u64 pc = mm2(mm2(sb2(0, sq(pb)), sb2(B.x, P.x)), inv2(pa));             /* psi_{k+2} = -psi_{k+1}^2 (x_{k+1}-x_1)/psi_k */
    hi = mm2(sb2(0, mm2(sq(pb), sq(pc))), sb2(C.x, B.x)); }                 /* psi_{2k+3} */
  *pm = mid; return sb2(0, mm2(lo, hi)); }

static u64 powm2(u64 a, u64 e) { u64 r = 1 % M2; a %= M2; while (e) { if (e & 1) r = mm2(r, a); a = mm2(a, a); e >>= 1; } return r; }
static const i64 PX[3] = {-1, 0, 1}, PY[3] = {1, 0, 0}, PS2[3] = {3, 1, 1};

/* kind: 'O','S','A', 'F' (failure); fills h[3], D */
static char heights(u64 p, i64 a, u64 *h, u64 *Dout, int *flag) {
  *flag = 0;
  if (((a % (i64)p) + (i64)p) % (i64)p == 0) return 'S';
  if (((a - 1) % (i64)p + (i64)p) % (i64)p == 0) return 'A';
  MP = p; M2 = p * p; NONUNIT = 0;
  u64 m0 = (u64)((i64)p + 1 - a);
  for (int i = 0; i < 3; i++) {
    /* per-point multiple m_i of ord(P_i mod p): strip factors 2 while (m_i/2) P_i = O mod p, so that (m_i/2) P_i != O
       (the height h(P) = q_p(N_m)/(2 m^2) is intrinsic: any m with mP in E^1 gives the same value; checked vs Program 1) */
    u64 m = m0; PP = p; Pt Pi = {(u64)((PX[i] % (i64)p + (i64)p) % (i64)p), (u64)PY[i], 0};
    while (!(m & 1) && emul(Pi, m / 2).inf) m /= 2;
    if (getenv("K57_MTIMES")) m *= (u64)atoi(getenv("K57_MTIMES"));
    u64 mmod = m % p, i2m2 = invmod_small(mp(2 % p, mp(mmod, mmod)) % p, p);
    u64 pm; i64 s2 = PS2[i]; if (RED && i == 1) s2 *= 2;
    u64 N = Nval(PX[i], PY[i], s2, m, &pm);
    if (pm % p) *flag |= 1;           /* psi_m not 0 mod p: m is not a multiple of the order (a_p wrong) */
    if (N % p == 0) { *flag |= 2; return 'F'; }
    u64 q = ((powm2(N, p - 1) + M2 - 1) % M2) / p;
    h[i] = (q % p) * i2m2 % p; }
  if (NONUNIT) { *flag |= 4; return 'F'; }
  u64 H12 = (h[2] + 2 * p - h[0] - h[1]) % p * ((p + 1) / 2) % p;
  *Dout = (h[0] * h[1] % p + p - H12 * H12 % p) % p;
  return 'O'; }

static int one(u64 p, i64 *ap_out, char *kind, u64 *h, u64 *D, int *nc_out, int *flag) {
  i64 cand[64]; PP = p; int nc = ap_bsgs(p, cand); *nc_out = nc; *flag = 0;
  if (nc < 1) { *kind = 'F'; *flag = 8; return 0; }
  *ap_out = cand[0]; PP = p;
  *kind = heights(p, cand[0], h, D, flag);
  if (nc > 1 && *kind == 'O') { /* ambiguous a_p: every candidate m is a multiple of the orders; D must agree */
    for (int u = 1; u < nc; u++) { u64 h2[3], D2; int f2; char k2 = heights(p, cand[u], h2, &D2, &f2);
      if (k2 != 'O' || D2 != *D) *flag |= 16; } }
  return 1; }

int main(int argc, char **argv) {
  if (getenv("K57_RED")) RED = atoi(getenv("K57_RED"));
  if (argc >= 2 && !strcmp(argv[1], "list")) {
    u64 p; while (scanf("%llu", (unsigned long long *)&p) == 1) {
      i64 a = 0; char kind; u64 h[3] = {0, 0, 0}, D = 0; int nc, flag;
      one(p, &a, &kind, h, &D, &nc, &flag);
      printf("%llu %lld %c %llu %llu %llu %llu nc=%d flag=%d\n", (unsigned long long)p, (long long)a, kind,
             (unsigned long long)h[0], (unsigned long long)h[1], (unsigned long long)h[2], (unsigned long long)D, nc, flag); }
    return 0; }
  if (argc >= 5 && !strcmp(argv[1], "census")) {
    u64 LO = strtoull(argv[2], 0, 10), HI = strtoull(argv[3], 0, 10), SAMP = strtoull(argv[4], 0, 10);
    u64 sq_ = isqrt64(HI) + 1; char *sm = calloc(sq_ + 1, 1); u64 *sp = malloc(sizeof(u64) * (sq_ + 1)); int ns = 0;
    for (u64 i = 2; i <= sq_; i++) if (!sm[i]) { sp[ns++] = i; for (u64 j = i * i; j <= sq_; j += i) sm[j] = 1; }
    const u64 SEG = 1 << 20; char *seg = malloc(SEG);
    u64 np = 0, nO = 0, nS = 0, nA = 0, nF = 0, namb = 0, nflag = 0, ord = 0; u64 chk = 0;
    for (u64 base = LO + 1; base <= HI; base += SEG) {
      u64 top = base + SEG - 1; if (top > HI) top = HI; memset(seg, 0, SEG);
      for (int t = 0; t < ns; t++) { u64 q = sp[t]; if (q * q > top) break;
        u64 st = (base + q - 1) / q * q; if (st < q * q) st = q * q; for (u64 j = st; j <= top; j += q) seg[j - base] = 1; }
      for (u64 n = base; n <= top; n++) { if (seg[n - base] || n < 5 || n == 389) continue;
        np++; i64 a; char kind; u64 h[3], D = 1; int nc, flag;
        one(n, &a, &kind, h, &D, &nc, &flag);
        if (nc > 1) namb++;
        if (flag) { nflag++; printf("FLAG p=%llu a=%lld kind=%c nc=%d flag=%d\n", (unsigned long long)n, (long long)a, kind, nc, flag); }
        if (kind == 'S') nS++; else if (kind == 'A') nA++; else if (kind == 'F') nF++;
        else { nO++; chk = chk * 1000003u + D;
          if (D == 0) printf("DZERO p=%llu a_p=%lld h=%llu,%llu,%llu\n", (unsigned long long)n, (long long)a,
                             (unsigned long long)h[0], (unsigned long long)h[1], (unsigned long long)h[2]);
          if (SAMP && (ord++ % SAMP) == 0) printf("SAMPLE %llu %lld %llu %llu %llu %llu\n", (unsigned long long)n, (long long)a,
                             (unsigned long long)h[0], (unsigned long long)h[1], (unsigned long long)h[2], (unsigned long long)D); } } }
    printf("RESULT k57jac lo=%llu hi=%llu primes=%llu ordinary_nonanom=%llu super=%llu anom=%llu fail=%llu amb=%llu flagged=%llu chk=%llu red=%d\n",
           (unsigned long long)LO, (unsigned long long)HI, (unsigned long long)np, (unsigned long long)nO, (unsigned long long)nS,
           (unsigned long long)nA, (unsigned long long)nF, (unsigned long long)namb, (unsigned long long)nflag, (unsigned long long)chk, RED);
    return 0; }
  fprintf(stderr, "usage\n"); return 1; }
