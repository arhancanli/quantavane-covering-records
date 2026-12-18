// A-19 max clique: bitset branch and bound with greedy colouring bound (Tomita MCQ / BBMC style).
// int mc(int n, const uint64_t *adj, int lb, long long nodelimit, int *wit, long long *nodes_out)
// returns omega (>= lb+? ) ; returns -1-best if node limit hit (best = witness size found).
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
static int N, W, best, aborted; static const uint64_t *A; static int *cur, *bw; static long long nodes, lim; static int STOP = 1<<30;
static uint64_t *pool; static int *ordp, *bndp;
static void expand(uint64_t *P, int d){
  if (aborted) return;
  if (++nodes > lim && lim > 0){ aborted = 1; return; }
  uint64_t *Q = pool + (size_t)(3*d+1)*W, *U = pool + (size_t)(3*d+2)*W;
  int *order = ordp + (size_t)d*N, *bound = bndp + (size_t)d*N; int k = 0, col = 0;
  memcpy(Q, P, 8*W);
  for(;;){ int any=0; for(int w=0;w<W;w++) if(Q[w]){any=1;break;} if(!any) break;
    col++; memcpy(U, Q, 8*W);
    for(int w=0; w<W; w++){ while(U[w]){ int b = __builtin_ctzll(U[w]); int v = w*64+b;
        U[w] &= U[w]-1; Q[w] &= ~(1ULL<<b);
        const uint64_t *av = A + (size_t)v*W; for(int z=w; z<W; z++) U[z] &= ~av[z];
        order[k] = v; bound[k] = col; k++; } } }
  for(int i=k-1;i>=0;i--){
    if (d + bound[i] <= best) return;
    int v = order[i]; const uint64_t *av = A + (size_t)v*W; int any = 0;
    uint64_t *np = pool + (size_t)(3*d+3)*W;  // next level P lives at slot 3(d+1)
    for(int w=0; w<W; w++){ np[w] = P[w] & av[w]; if(np[w]) any=1; }
    cur[d] = v;
    if(!any){ if(d+1 > best){ best = d+1; memcpy(bw, cur, sizeof(int)*(d+1)); if(best >= STOP){ aborted = 2; return; } } }
    else expand(np, d+1);
    if (aborted) return;
    P[v>>6] &= ~(1ULL<<(v&63));
  }
}
int mc(int n, const uint64_t *adj, int lb, long long nodelimit, int *wit, long long *nodes_out){
  N = n; W = (n+63)/64; A = adj; best = lb; aborted = 0; nodes = 0; lim = nodelimit;
  int D = n+2; pool = calloc((size_t)(3*D+6)*W, 8); ordp = malloc(sizeof(int)*(size_t)D*n); bndp = malloc(sizeof(int)*(size_t)D*n);
  cur = malloc(sizeof(int)*D); bw = wit;
  uint64_t *P = pool; for(int v=0; v<n; v++) P[v>>6] |= 1ULL<<(v&63);
  expand(P, 0);
  free(pool); free(ordp); free(bndp); free(cur); *nodes_out = nodes;
  return aborted == 1 ? -1-best : best;
}
void mc_set_stop(int s){ STOP = s; }
