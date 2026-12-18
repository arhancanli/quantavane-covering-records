/* ES-17 program A (C). Independent of program B (es17_lineB.py).
   Mode pts:  es17_splitA pts FILE n
       FILE = 'x y [label]' per line (integers, |coord| < 2^61). Orientation exact (__int128).
       Largest convex polygon by anchor/angle-sort dynamic programming (no 4-subset test).
       Line splits = line through each pair p,q; the two open sides, p and q put on either side (4 ways).
       (Every strict line split arises so: translate, then rotate a separating line until it touches two points.)
       Prints the number of splits with both sides (n-1)-gon-free.
   Mode sig:  es17_splitA sig n NMIN NMAX [sidegon m] [chunk K c]
       Enumerates ALL rank-3 signotopes on N = 3..NMAX elements (labelled, x-ordered; 4-element monotonicity
       axiom checked), pruning those with a convex n-gon (convex = every 4-subset convex), and for every
       n-gon-free one with N >= NMIN tests the pseudoline split through each pair (same 4 ways) for sides
       with no convex m-gon (default m = n-1). For N <= 8 every signotope is realisable, so this is LINESPLIT. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef __int128 i128;
#define MP 72
static int NP; static long long X[MP], Y[MP];
static signed char OR[MP][MP][MP];

static int maxgon(const int *idx, int m) {
    if (m < 3) return m;
    int best = 2; int cand[MP]; static int dp[MP][MP];
    for (int a = 0; a < m; a++) {
        int p = idx[a], k = 0;
        for (int b = 0; b < m; b++) { int q = idx[b]; if (q == p) continue;
            if (Y[q] > Y[p] || (Y[q] == Y[p] && X[q] > X[p])) cand[k++] = q; }
        for (int i = 1; i < k; i++) { int v = cand[i], j = i - 1;
            while (j >= 0 && OR[p][v][cand[j]] > 0) { cand[j + 1] = cand[j]; j--; } cand[j + 1] = v; }
        for (int j = 0; j < k; j++) for (int l = j + 1; l < k; l++) {
            int v = 3;
            for (int i = 0; i < j; i++) if (OR[cand[i]][cand[j]][cand[l]] > 0 && dp[i][j] + 1 > v) v = dp[i][j] + 1;
            dp[j][l] = v;
            if (OR[cand[j]][cand[l]][p] > 0 && v > best) best = v;
        }
    }
    return best;
}

static int mode_pts(const char *fn, int n) {
    FILE *f = fopen(fn, "r"); if (!f) { perror(fn); return 2; }
    char line[512]; NP = 0;
    while (fgets(line, sizeof line, f)) { long long x, y; if (line[0] == '#') continue;
        if (sscanf(line, "%lld %lld", &x, &y) == 2) { if (NP >= MP) { fprintf(stderr, "too many\n"); return 2; }
            if (llabs(x) > (1LL << 61) || llabs(y) > (1LL << 61)) { fprintf(stderr, "coord too big\n"); return 2; }
            X[NP] = x; Y[NP] = y; NP++; } }
    fclose(f);
    for (int a = 0; a < NP; a++) for (int b = 0; b < NP; b++) for (int c = 0; c < NP; c++) {
        i128 v = (i128)(X[b] - X[a]) * (Y[c] - Y[a]) - (i128)(Y[b] - Y[a]) * (X[c] - X[a]);
        OR[a][b][c] = v > 0 ? 1 : (v < 0 ? -1 : 0);
        if (a != b && b != c && a != c && v == 0) { fprintf(stderr, "collinear %d %d %d\n", a, b, c); return 2; } }
    int all[MP]; for (int i = 0; i < NP; i++) all[i] = i;
    int mg = maxgon(all, NP);
    long tried = 0, good = 0; unsigned long long firstgood = 0;
    for (int p = 0; p < NP; p++) for (int q = p + 1; q < NP; q++) {
        unsigned long long L = 0; for (int r = 0; r < NP; r++) if (r != p && r != q && OR[p][q][r] > 0) L |= 1ULL << r;
        for (int w = 0; w < 4; w++) {
            unsigned long long A = L | ((w & 1) ? 1ULL << p : 0) | ((w & 2) ? 1ULL << q : 0);
            int ia[MP], ib[MP], na = 0, nb = 0;
            for (int r = 0; r < NP; r++) { if (A >> r & 1) ia[na++] = r; else ib[nb++] = r; }
            if (na == 0 || nb == 0) continue;
            tried++;
            if (maxgon(ia, na) <= n - 2 && maxgon(ib, nb) <= n - 2) { if (!good) firstgood = A; good++; }
        }
    }
    printf("RESULT es17_splitA pts %s n=%d N=%d maxgon=%d ngon_free=%d splits_tried=%ld good=%ld first_good_mask=%llx LINESPLIT=%s\n",
           fn, n, NP, mg, mg <= n - 1, tried, good, firstgood, good ? "HOLDS" : "FAILS");
    return 0;
}

/* ---------------- signotope mode ---------------- */
#define MS 13
static signed char S3[MS][MS][MS];
static int NG, SG, NMIN, NMAX, CK = 1, CC = 0; static long c6 = 0;
static uint32_t cs[8][20000]; static int csn[8];
static long cnt[MS + 1], fails[MS + 1];
static int printed = 0;
static inline int chi(int a, int b, int c) { int s = 1, t;
    if (a > b) { t = a; a = b; b = t; s = -s; } if (b > c) { t = b; b = c; c = t; s = -s; } if (a > b) { t = a; a = b; b = t; s = -s; }
    return s * S3[a][b][c]; }
static inline int inside(int x, int y, int z, int w) { int u = chi(y, z, x); return u == chi(z, w, x) && u == chi(w, y, x); }
static inline int conv4(int a, int b, int c, int d) {
    return !inside(a, b, c, d) && !inside(b, a, c, d) && !inside(c, a, b, d) && !inside(d, a, b, c); }

static int split_ok(int N) {  /* N elements 0..N-1 */
    uint32_t full = (N == 32) ? 0xffffffffu : ((1u << N) - 1);
    for (int p = 0; p < N; p++) for (int q = p + 1; q < N; q++) {
        uint32_t L = 0; for (int r = 0; r < N; r++) if (r != p && r != q && chi(p, q, r) > 0) L |= 1u << r;
        for (int w = 0; w < 4; w++) {
            uint32_t A = L | ((w & 1) ? 1u << p : 0) | ((w & 2) ? 1u << q : 0), B = full & ~A;
            int bad = 0;
            if (SG <= 3) { bad = (__builtin_popcount(A) >= 3 || __builtin_popcount(B) >= 3); }
            else for (int i = 0; i < csn[SG] && !bad; i++) { uint32_t m = cs[SG][i]; if ((m & A) == m || (m & B) == m) bad = 1; }
            if (!bad) return 1;
        }
    }
    return 0;
}
static void add_elem(int N);
static void finish_elem(int N) {  /* element N now complete; elements 0..N present */
    int save[8]; memcpy(save, csn, sizeof save);
    static unsigned char ok4[MS][MS][MS];
    int top = NG > SG ? NG : SG;
    int old3 = csn[3];
    for (int a = 0; a < N; a++) for (int b = a + 1; b < N; b++) cs[3][csn[3]++] = (1u << a) | (1u << b) | (1u << N);
    for (int a = 0; a < N; a++) for (int b = a + 1; b < N; b++) for (int c = b + 1; c < N; c++) ok4[a][b][c] = conv4(a, b, c, N);
    int pruned = 0;
    for (int s = 4; s <= top && !pruned; s++) {
        int lim = save[s - 1]; if (s - 1 == 3) lim = old3;
        for (int i = 0; i < lim; i++) {
            uint32_t T = cs[s - 1][i]; int el[8], k = 0;
            for (int r = 0; r < N; r++) if (T >> r & 1) el[k++] = r;
            int good = 1;
            for (int x = 0; x < k && good; x++) for (int y = x + 1; y < k && good; y++) for (int z = y + 1; z < k && good; z++)
                if (!ok4[el[x]][el[y]][el[z]]) good = 0;
            if (good) { if (s >= NG) { pruned = 1; break; } cs[s][csn[s]++] = T | (1u << N); }
        }
    }
    if (!pruned) {
        int npts = N + 1;
        if (npts == 6) c6++;
        if (npts != 6 || CK == 1 || (c6 % CK) == CC) {
            if (npts >= NMIN) { cnt[npts]++;
                if (!split_ok(npts)) { fails[npts]++;
                    if (printed < 3) { printed++; printf("FAIL N=%d sig:", npts);
                        for (int a = 0; a < npts; a++) for (int b = a + 1; b < npts; b++) for (int c = b + 1; c < npts; c++) putchar(S3[a][b][c] > 0 ? '+' : '-');
                        putchar('\n'); } } }
            if (npts < NMAX) add_elem(N + 1);
        }
    }
    memcpy(csn, save, sizeof save);
}
static int PI[MS * MS], PJ[MS * MS];
static void assign(int N, int pos, int np, const int *pi, const int *pj) {
    if (pos == np) { finish_elem(N); return; }
    int i = pi[pos], j = pj[pos];
    for (int s = 1; s >= -1; s -= 2) {
        S3[i][j][N] = s; int ok = 1;
        for (int a = 0; a < i && ok; a++) {
            int v[4] = { S3[i][j][N], S3[a][j][N], S3[a][i][N], S3[a][i][j] }, ch = 0;
            for (int t = 0; t < 3; t++) if (v[t] != v[t + 1]) ch++;
            if (ch > 1) ok = 0;
        }
        if (ok) assign(N, pos + 1, np, pi, pj);
    }
}
static void add_elem(int N) {
    int pi[MS * MS], pj[MS * MS], np = 0;
    for (int j = 1; j < N; j++) for (int i = 0; i < j; i++) { pi[np] = i; pj[np] = j; np++; }
    assign(N, 0, np, pi, pj);
}
static int mode_sig(int argc, char **argv) {
    NG = atoi(argv[2]); NMIN = atoi(argv[3]); NMAX = atoi(argv[4]); SG = NG - 1;
    for (int i = 5; i + 1 < argc; i++) {
        if (!strcmp(argv[i], "sidegon")) SG = atoi(argv[i + 1]);
        if (!strcmp(argv[i], "chunk")) { CK = atoi(argv[i + 1]); CC = atoi(argv[i + 2]); } }
    if (NMAX > MS || NG > 7 || SG > 7) { fprintf(stderr, "limits\n"); return 2; }
    /* elements 0,1,2: one triple, both signs */
    for (int s = 1; s >= -1; s -= 2) {
        S3[0][1][2] = s; memset(csn, 0, sizeof csn); cs[3][0] = 7; csn[3] = 1;
        if (3 >= NMIN) { cnt[3]++; if (!split_ok(3)) fails[3]++; }
        if (NMAX > 3) add_elem(3);
    }
    for (int N = NMIN; N <= NMAX; N++)
        printf("RESULT es17_splitA sig n=%d sidegon=%d chunk=%d/%d N=%d ngon_free=%ld no_split=%ld\n", NG, SG, CC, CK, N, cnt[N], fails[N]);
    return 0;
}

/* Mode pts2: 2-line splits. Colourings of the 4 cells of two lines (no point on a line): XOR (opposite quadrants)
   and wedge (one quadrant vs three). Separations = distinct line-split masks. Prints counts of good colourings. */
static int sidegood(unsigned long long A, int n) {
    int ia[MP], ib[MP], na = 0, nb = 0;
    for (int r = 0; r < NP; r++) { if (A >> r & 1) ia[na++] = r; else ib[nb++] = r; }
    if (na == 0 || nb == 0) return 0;
    return maxgon(ia, na) <= n - 2 && maxgon(ib, nb) <= n - 2;
}
static int mode_pts2(const char *fn, int n) {
    if (mode_pts(fn, n)) return 2;
    unsigned long long full = (NP == 64) ? ~0ULL : ((1ULL << NP) - 1);
    static unsigned long long M[8192]; int nm = 0;
    for (int p = 0; p < NP; p++) for (int q = p + 1; q < NP; q++) {
        unsigned long long L = 0; for (int r = 0; r < NP; r++) if (r != p && r != q && OR[p][q][r] > 0) L |= 1ULL << r;
        for (int w = 0; w < 4; w++) {
            unsigned long long A = L | ((w & 1) ? 1ULL << p : 0) | ((w & 2) ? 1ULL << q : 0);
            if (A == 0 || A == full) continue;
            if (A & 1) A = full & ~A;  /* canonical: point 0 on side B */
            int dup = 0; for (int i = 0; i < nm; i++) if (M[i] == A) { dup = 1; break; }
            if (!dup) M[nm++] = A; } }
    long xr = 0, wd = 0, tried = 0;
    for (int i = 0; i < nm; i++) for (int j = i + 1; j < nm; j++) {
        unsigned long long a = M[i], b = M[j];
        tried++;
        if (sidegood(a ^ b, n)) xr++;
        unsigned long long W[4] = { a & b, a & (full & ~b), (full & ~a) & b, (full & ~a) & (full & ~b) };
        for (int t = 0; t < 4; t++) if (sidegood(W[t], n)) wd++;
    }
    printf("RESULT es17_splitA pts2 %s n=%d N=%d distinct_line_splits=%d pairs=%ld xor_good=%ld wedge_good=%ld\n", fn, n, NP, nm, tried, xr, wd);
    return 0;
}
int main(int argc, char **argv) {
    if (argc >= 4 && !strcmp(argv[1], "pts2")) return mode_pts2(argv[2], atoi(argv[3]));
    if (argc >= 4 && !strcmp(argv[1], "pts")) return mode_pts(argv[2], atoi(argv[3]));
    if (argc >= 5 && !strcmp(argv[1], "sig")) return mode_sig(argc, argv);
    fprintf(stderr, "usage\n"); return 2;
}
