// Referee 19 Dec 2026 (own code). 3-ary local rules on P5 = C5 (types per coordinate: 0 equal, 1 diff +-1, 2 diff +-2).
// Rule bit index = T0*9+T1*3+T2-1 (coordinate 0 = most significant base-5 digit), bit value = colour.
// Colouring is Cayley on Z5^3, so a mono K7 exists iff N_c(0) holds a K6 in colour c.
// modes: ./ref_k7 sample <permille*10> <seed> | ./ref_k7 full | ./ref_k7 omega r1 r2 ...
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128;
static u128 TB[26][125]; // TB[t][v] = set of u (1..124) with type(u-v)=t, v in 1..124
static int tp(int d){ d=((d%5)+5)%5; return d==0?0:((d==1||d==4)?1:2); }
static int typ(int a,int b){ int t=0, m=25; for(int k=0;k<3;k++){ t=t*3+tp((a/m)%5-(b/m)%5); m/=5; } return t-1; }
static u128 ADJ[125];
static int pc(u128 x){ return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64)); }
static int lowbit(u128 x){ uint64_t lo=(uint64_t)x; return lo? __builtin_ctzll(lo) : 64+__builtin_ctzll((uint64_t)(x>>64)); }
static int findk(u128 P,int k){ if(k==0) return 1; while(pc(P)>=k){ int v=lowbit(P); P&=~(((u128)1)<<v); if(findk(P&ADJ[v],k-1)) return 1; } return 0; }
static int best;
static void maxc(u128 P,int sz){ if(!P){ if(sz>best) best=sz; return; } while(P){ if(sz+pc(P)<=best) return; int v=lowbit(P); P&=~(((u128)1)<<v); maxc(P&ADJ[v],sz+1);} }
static u128 build(uint32_t r,int c){ u128 N=0; for(int v=1;v<125;v++) if(((r>>typ(v,0))&1)==(uint32_t)c) N|=((u128)1)<<v;
  for(int v=1;v<125;v++) if((N>>v)&1){ u128 a=0; for(int t=0;t<26;t++) if(((r>>t)&1)==(uint32_t)c) a|=TB[t][v]; ADJ[v]=a&N; } return N; }
static int hasK7(uint32_t r,int c){ u128 N=build(r,c); return findk(N,6); }
static int omega(uint32_t r,int c){ u128 N=build(r,c); best=0; maxc(N,0); return best+1; }
int main(int argc,char**argv){
  for(int t=0;t<26;t++) for(int v=0;v<125;v++) TB[t][v]=0;
  for(int v=1;v<125;v++) for(int u=1;u<125;u++) if(u!=v) TB[typ(u,v)][v]|=((u128)1)<<u;
  if(argc>1 && !strcmp(argv[1],"omega")){ for(int i=2;i<argc;i++){ uint32_t r=strtoul(argv[i],0,10); printf("OMEGA %u c1=%d c0=%d\n",r,omega(r,1),omega(r,0)); } return 0; }
  int full = argc>1 && !strcmp(argv[1],"full"); double frac = full?1.0:atof(argv[2])/1000.0; uint64_t s = full?0:strtoull(argv[3],0,10)*2654435761ULL+1;
  long long tested=0, surv=0;
  for(uint64_t r=0;r<(1ULL<<26);r++){
    if(!full){ s ^= s<<13; s ^= s>>7; s ^= s<<17; if((double)(s>>11)/9007199254740992.0 >= frac) continue; }
    tested++;
    if(hasK7((uint32_t)r,1) || hasK7((uint32_t)r,0)) continue;
    surv++; printf("SURV %llu c1=%d c0=%d\n",(unsigned long long)r,omega(r,1),omega(r,0)); fflush(stdout);
  }
  printf("RESULT ref_k7 mode=%s tested=%lld survivors=%lld\n", full?"full":"sample", tested, surv); return 0; }
