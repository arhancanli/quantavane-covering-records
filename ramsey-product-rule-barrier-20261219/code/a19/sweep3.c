// A-19 factory part 1: ALL 3-ary local rules F:{E,R,B}^3-(E,E,E)->{R,B} on the 2-state seed P5 (Paley(5) = C5),
// product on Z5^3 (Cayley, N = 125). Canonical under S3 (coords) x (Z2)^3 (R<->B input swap per coord, an
// automorphism x->2x of P5) x Z2 (output swap). omega = 1 + omega(N(0)) per colour; returns max(omega_R, omega_B).
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
void mc_set_stop(int s);
int mc(int n, const uint64_t *adj, int lb, long long nodelimit, int *wit, long long *nodes_out);
static int T[124], D[124][124]; static uint32_t tab[96][4][256]; static int ready = 0;
static int typ(int d){ return d==0 ? 0 : (d==1||d==4) ? 1 : 2; }
static void init(void){
  int v[124][3];
  for(int k=0;k<124;k++){ int x=k+1; v[k][0]=x/25; v[k][1]=(x/5)%5; v[k][2]=x%5; T[k]=typ(v[k][0])*9+typ(v[k][1])*3+typ(v[k][2])-1; }
  for(int i=0;i<124;i++) for(int j=0;j<124;j++){ if(i==j){D[i][j]=-1;continue;}
    int a=(v[i][0]-v[j][0]+5)%5, b=(v[i][1]-v[j][1]+5)%5, c=(v[i][2]-v[j][2]+5)%5; D[i][j]=a*25+b*5+c-1; }
  int perms[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}}; int g=0;
  for(int p=0;p<6;p++) for(int sw=0;sw<8;sw++) for(int fl=0;fl<2;fl++,g++){
    int img[26];
    for(int t=0;t<26;t++){ int x=t+1, r[3]={x/9,(x/3)%3,x%3}, s[3];
      for(int i=0;i<3;i++){ int q=r[perms[p][i]]; if(q && ((sw>>i)&1)) q=3-q; s[i]=q; }
      img[t]=s[0]*9+s[1]*3+s[2]-1; }
    for(int byte=0;byte<4;byte++) for(int val=0;val<256;val++){ uint32_t o=0;
      for(int b=0;b<8;b++){ int t=byte*8+b; if(t>=26) break; int bit=(val>>b)&1; if(fl) bit^=1; if(bit) o|=1u<<img[t]; }
      tab[g][byte][val]=o; } }
  ready=1;
}
static int omega_col(uint32_t r, int c){
  int m[124], n=0; for(int k=0;k<124;k++) if((int)((r>>T[k])&1)==c) m[n++]=k;
  if(n==0) return 1; int W=(n+63)/64; uint64_t A[124*2]; memset(A,0,sizeof(A));
  for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) if((int)((r>>T[D[m[i]][m[j]]])&1)==c){ A[i*W+(j>>6)]|=1ULL<<(j&63); A[j*W+(i>>6)]|=1ULL<<(i&63); }
  int wit[130]; long long nd; int w=mc(n,A,0,0,wit,&nd); return 1+w;
}
// sweep rules in [lo,hi); hist[w]++ for canonical rules; survivors (max omega <= thr) written to out (cap); returns #canonical
long long sweep3(uint32_t lo, uint32_t hi, int thr, long long *hist, uint32_t *out, long long cap, long long *nout){
  if(!ready) init(); long long canon=0; *nout=0;
  for(uint32_t r=lo;r<hi;r++){
    int is_min=1;
    for(int g=1; g<96; g++){ uint32_t im=tab[g][0][r&255]|tab[g][1][(r>>8)&255]|tab[g][2][(r>>16)&255]|tab[g][3][(r>>24)&255];
      if(im<r){ is_min=0; break; } }
    if(!is_min) continue; canon++;
    mc_set_stop(thr); int wr=omega_col(r,1); int w=wr; if(wr<=thr){ int wb=omega_col(r,0); w = wr>wb?wr:wb; } mc_set_stop(1<<30); hist[w]++;
    if(w<=thr && *nout<cap) out[(*nout)++]=r;
  }
  return canon;
}
int omega3(uint32_t r, int c){ if(!ready) init(); return omega_col(r,c); }
