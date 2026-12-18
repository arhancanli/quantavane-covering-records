/* Referee program (independent): signotope enumeration + line splits; real point sets + line splits. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef __int128 i128;
#define MAXP 70
/* ---------- point mode ---------- */
int NP; long long X[MAXP], Y[MAXP]; int LAB[MAXP];
signed char O[MAXP][MAXP][MAXP];
static int cupT[MAXP][MAXP], capT[MAXP][MAXP];
int maxgon(const int *id, int m){
  int best = m<3? m:3; if(m<3) return m;
  for(int u=0;u<m;u++){
    for(int j=u+1;j<m;j++){
      cupT[u][j]=capT[u][j]=2;
      for(int i=u+1;i<j;i++){
        int bc=0,bk=0;
        for(int h=u;h<i;h++){
          signed char o=O[id[h]][id[i]][id[j]];
          if(cupT[h][i]>0 && o>0 && cupT[h][i]+1>bc) bc=cupT[h][i]+1;
          if(capT[h][i]>0 && o<0 && capT[h][i]+1>bk) bk=capT[h][i]+1;
        }
        cupT[i][j]=bc; capT[i][j]=bk;
      }
    }
    for(int v=u+1;v<m;v++){ int bc=0,bk=0;
      for(int i=u;i<v;i++){ if(cupT[i][v]>bc)bc=cupT[i][v]; if(capT[i][v]>bk)bk=capT[i][v]; }
      if(bc+bk-2>best) best=bc+bk-2; }
  }
  return best;
}
int cmpu(const void*a,const void*b){uint64_t x=*(uint64_t*)a,y=*(uint64_t*)b;return x<y?-1:x>y;}
int ptsmode(const char*fn,int n){
  FILE*f=fopen(fn,"r"); char line[512]; NP=0;
  while(fgets(line,512,f)){ long long a,b; int l=-1; int r=sscanf(line,"%lld %lld %d",&a,&b,&l); if(r>=2){X[NP]=a;Y[NP]=b;LAB[NP]=(r==3?l:-1);NP++;} }
  fclose(f);
  for(int i=1;i<NP;i++) if(X[i]<=X[i-1]){printf("ERROR x not strictly increasing at %d\n",i);return 1;}
  long long zero=0;
  for(int a=0;a<NP;a++)for(int b=0;b<NP;b++)for(int c=0;c<NP;c++){ if(a==b||b==c||a==c){O[a][b][c]=0;continue;}
    i128 d=(i128)(X[b]-X[a])*(i128)(Y[c]-Y[a])-(i128)(Y[b]-Y[a])*(i128)(X[c]-X[a]); O[a][b][c]= d>0?1:(d<0?-1:0); if(d==0)zero++; }
  int all[MAXP]; for(int i=0;i<NP;i++)all[i]=i;
  int mg=maxgon(all,NP);
  /* P2 + Lemma B if labels */
  int p2bad=-1, lemB=-1;
  if(LAB[0]>=0){ p2bad=0; for(int a=0;a<NP;a++)for(int b=a+1;b<NP;b++)for(int c=b+1;c<NP;c++) if(LAB[a]<LAB[b]&&LAB[b]<LAB[c]&&O[a][b][c]<=0)p2bad++;
    int maxl=0; for(int i=0;i<NP;i++) if(LAB[i]>maxl)maxl=LAB[i];
    lemB=0; for(int t=0;t<maxl;t++){ int id[MAXP],m=0; for(int i=0;i<NP;i++) if(LAB[i]==t||LAB[i]==t+1) id[m++]=i; if(maxgon(id,m)>=n-1) lemB++; }
    printf("blocks=%d P2_violations=%d LemmaB_pairs_with_(n-1)gon=%d/%d\n",maxl+1,p2bad,lemB,maxl);
  }
  uint64_t *parts=malloc(sizeof(uint64_t)*4*NP*NP); int np=0; uint64_t full=(NP==64)?~0ULL:((1ULL<<NP)-1);
  for(int p=0;p<NP;p++)for(int q=p+1;q<NP;q++){ uint64_t base=0; for(int r=0;r<NP;r++) if(r!=p&&r!=q&&O[p][q][r]>0) base|=1ULL<<r;
    for(int s=0;s<4;s++){ uint64_t A=base; if(s&1)A|=1ULL<<p; if(s&2)A|=1ULL<<q; uint64_t B=full&~A; if(A==0||B==0)continue;
      uint64_t key= (A&1)?A:B; parts[np++]=key; } }
  qsort(parts,np,sizeof(uint64_t),cmpu); int nd=0; for(int i=0;i<np;i++) if(i==0||parts[i]!=parts[i-1]) parts[nd++]=parts[i];
  int good=0;
  for(int i=0;i<nd;i++){ uint64_t A=parts[i]; int ia[MAXP],ib[MAXP],ma=0,mb=0; for(int r=0;r<NP;r++){ if(A>>r&1) ia[ma++]=r; else ib[mb++]=r; }
    if(maxgon(ia,ma)>=n-1) continue; if(maxgon(ib,mb)>=n-1) continue; good++;
    printf("good split: |A|=%d |B|=%d A=",ma,mb); for(int r=0;r<ma;r++)printf("%d,",ia[r]); printf("\n"); }
  printf("RESULT refpts %s n=%d N=%d collinear_triples=%lld maxgon=%d distinct_line_partitions=%d good=%d LINESPLIT=%s\n",fn,n,NP,zero/6,mg,nd,good,good?"HOLDS":"FAILS");
  return 0;
}
/* ---------- signotope mode ---------- */
signed char C3[12][12][12]; int G, NMAX; long long cnt[13], nosplit[13]; FILE*dump[13];
static unsigned char cvx[1<<10], has[1<<10];
int sg(int a,int b,int c){int s=1,t; if(a>b){t=a;a=b;b=t;s=-s;} if(b>c){t=b;b=c;c=t;s=-s;} if(a>b){t=a;a=b;b=t;s=-s;} return s*C3[a][b][c];}
int inside(int p,int x,int y,int z){int s=sg(x,y,z); return sg(x,y,p)==s&&sg(y,z,p)==s&&sg(z,x,p)==s;}
int conv4(int a,int b,int c,int d){ return !inside(a,b,c,d)&&!inside(b,a,c,d)&&!inside(c,a,b,d)&&!inside(d,a,b,c);}
int SIDEG;
void complete(int N){
  int bad=0;
  for(int m=0;m<(1<<N);m++){ int pc=__builtin_popcount(m);
    if(pc<=3) cvx[m]=1;
    else if(pc==4){ int e[4],k=0; for(int i=0;i<N;i++) if(m>>i&1) e[k++]=i; cvx[m]=conv4(e[0],e[1],e[2],e[3]); }
    else { cvx[m]=1; for(int i=0;i<N;i++) if((m>>i&1) && !cvx[m^(1<<i)]){cvx[m]=0;break;} }
    if(pc==G && cvx[m]) {bad=1;}
  }
  if(bad) return;
  cnt[N]++;
  if(dump[N]){ for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)for(int k=j+1;k<N;k++) fputc(C3[i][j][k]>0?'+':'-',dump[N]); fputc('\n',dump[N]); }
  for(int m=0;m<(1<<N);m++){ int pc=__builtin_popcount(m); has[m]= (pc==SIDEG && cvx[m]); if(!has[m]) for(int i=0;i<N;i++) if((m>>i&1)&&has[m^(1<<i)]){has[m]=1;break;} }
  int ok=0; int full=(1<<N)-1;
  for(int p=0;p<N&&!ok;p++)for(int q=p+1;q<N&&!ok;q++){ int base=0; for(int r=0;r<N;r++) if(r!=p&&r!=q&&sg(p,q,r)>0) base|=1<<r;
    for(int s=0;s<4;s++){ int A=base|((s&1)?1<<p:0)|((s&2)?1<<q:0); int B=full&~A; if(!has[A]&&!has[B]){ok=1;break;} } }
  if(!ok) nosplit[N]++;
}
void assign(int k,int j,int i);
void nextelem(int k){ /* element k just completed -> N=k+1 */ complete(k+1); }
void assign(int k,int j,int i){
  if(j==k){ int N=k+1; long long before=cnt[N]; complete(N); if(cnt[N]>before && N<NMAX) assign(k+1,1,0); return; }
  for(int s=1;s>=-1;s-=2){ C3[i][j][k]=s; int ok=1;
    for(int a=0;a<i&&ok;a++){ int v[4]={C3[a][i][j],C3[a][i][k],C3[a][j][k],C3[i][j][k]}; int ch=0; for(int t=0;t<3;t++) if(v[t]!=v[t+1]) ch++; if(ch>1) ok=0; }
    if(ok){ int ni=i+1,nj=j; if(ni==j){nj=j+1;ni=0;} assign(k,nj,ni);} }
}
int main(int argc,char**argv){
  if(argc>=4 && !strcmp(argv[1],"pts")) return ptsmode(argv[2],atoi(argv[3]));
  /* sig G NMAX [dumpprefix] : signotopes with no convex G-set; split sides must have no convex (G-1)-set */
  G=atoi(argv[2]); NMAX=atoi(argv[3]); SIDEG=(argc>=6)?atoi(argv[5]):G-1;
  if(argc>=5) for(int N=3;N<=NMAX && N<=8;N++){ char fn[256]; sprintf(fn,"%s_N%d.txt",argv[4],N); dump[N]=fopen(fn,"w"); }
  cnt[3]=0; assign(2,1,0);
  for(int N=3;N<=NMAX;N++) printf("RESULT refsig G=%d N=%d count=%lld no_line_split=%lld\n",G,N,cnt[N],nosplit[N]);
  for(int N=3;N<=8;N++) if(dump[N]) fclose(dump[N]);
  return 0;
}
