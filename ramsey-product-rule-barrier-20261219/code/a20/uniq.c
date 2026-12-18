// A-20 program 2 for A-19 F4: over ALL 2^26 3-ary local rules on P5 (no symmetry reduction), find every rule whose
// Cayley colouring of Z5^3 (N 125) has NO monochromatic K7 in either colour. Gray-code order: one type flips per step,
// the colour-1 adjacency is updated by XOR. Clique test: plain DFS with popcount pruning (no colouring bound; independent
// of A-19 mc.c/sweep3.c). For each survivor prints rule, exact omega_1, omega_0.
// build: cc -O3 -march=native -o uniq uniq.c ; run: ./uniq > logs/uniq.out
#include <stdio.h>
#include <stdint.h>
#include <string.h>
typedef struct { uint64_t w[2]; } S;
static S A1[124], TM[26][124], TV[26], ALL; static int TY[124], DD[124][124];
static inline int pc(S a){ return __builtin_popcountll(a.w[0]) + __builtin_popcountll(a.w[1]); }
static inline S and_(S a, S b){ S r = {{a.w[0]&b.w[0], a.w[1]&b.w[1]}}; return r; }
static inline int empty(S a){ return !(a.w[0]|a.w[1]); }
static int col; // colour searched
static inline S adj(int v){ if(col) return A1[v]; S r = {{ALL.w[0]^A1[v].w[0], ALL.w[1]^A1[v].w[1]}}; r.w[v>>6] &= ~(1ULL<<(v&63)); return r; }
static int has(S P, int k){        // clique of size k inside P ?
  if(k == 0) return 1; if(pc(P) < k) return 0;
  while(!empty(P)){
    int v = P.w[0] ? __builtin_ctzll(P.w[0]) : 64 + __builtin_ctzll(P.w[1]);
    P.w[v>>6] &= ~(1ULL<<(v&63));
    if(pc(P) < k-1) return 0;
    if(has(and_(P, adj(v)), k-1)) return 1;
  }
  return 0;
}
static int nb(uint32_t r, int c){ S N = {{0,0}}; for(int t=0;t<26;t++) if((int)((r>>t)&1)==c){ N.w[0]|=TV[t].w[0]; N.w[1]|=TV[t].w[1]; } (void)N; return 0; }
static S nbhd(uint32_t r, int c){ S N = {{0,0}}; for(int t=0;t<26;t++) if((int)((r>>t)&1)==c){ N.w[0]|=TV[t].w[0]; N.w[1]|=TV[t].w[1]; } return N; }
static int omega(uint32_t r, int c){ col = c; S N = nbhd(r, c); int k = 0; while(has(N, k+1)) k++; return k+1; }
int main(void){
  int v[124][3];
  for(int i=0;i<124;i++){ int x=i+1; v[i][0]=x/25; v[i][1]=(x/5)%5; v[i][2]=x%5; }
  #define TP(d) ((d)==0?0:(((d)==1||(d)==4)?1:2))
  memset(TM,0,sizeof TM); memset(TV,0,sizeof TV); ALL.w[0]=ALL.w[1]=0;
  for(int i=0;i<124;i++){ ALL.w[i>>6] |= 1ULL<<(i&63); TY[i] = TP(v[i][0])*9+TP(v[i][1])*3+TP(v[i][2])-1; TV[TY[i]].w[i>>6] |= 1ULL<<(i&63); }
  for(int i=0;i<124;i++) for(int j=0;j<124;j++) if(i!=j){
    int t = TP((v[i][0]-v[j][0]+5)%5)*9 + TP((v[i][1]-v[j][1]+5)%5)*3 + TP((v[i][2]-v[j][2]+5)%5) - 1; DD[i][j]=t; TM[t][i].w[j>>6] |= 1ULL<<(j&63); }
  memset(A1,0,sizeof A1); uint32_t r = 0; long long surv = 0, n7_1 = 0;
  for(uint64_t g=0; g < (1ULL<<26); g++){
    if(g){ int t = __builtin_ctzll(g); r ^= 1u<<t; for(int i=0;i<124;i++){ A1[i].w[0]^=TM[t][i].w[0]; A1[i].w[1]^=TM[t][i].w[1]; } }
    col = 1; S N1 = nbhd(r,1); if(has(N1, 6)) { n7_1++; continue; }
    col = 0; S N0 = nbhd(r,0); if(has(N0, 6)) continue;
    surv++; printf("SURV %u %d %d\n", r, omega(r,1), omega(r,0));
  }
  printf("RESULT uniq rules=%llu survivors(no mono K7)=%lld red_K7=%lld\n", 1ULL<<26, surv, n7_1);
  return 0;
}
