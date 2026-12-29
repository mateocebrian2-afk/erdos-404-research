/* pairsample.c: sampled version of pairtest.c, for precisions where enumerating all units is too slow.
   Same quantities as pairtest.c (block v at precision j, block v+1 at precision j-1, w absorbed):
   b1(w) = prod_r |cos(pi w P_r / p^j)|,  b2(w) = prod_r |cos(pi w Q P'_r / p^(j-1))|.
   w is drawn uniformly from the units mod p^j (N draws per start); products are reduced exactly mod p^j
   with 128-bit arithmetic, so precisions up to p^j < 2^63 are fine.
   Usage: pairsample p j nstarts seed N [n0]   (with n0 given, nstarts is ignored and that start is used) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t rng=88172645463325252ULL; static uint64_t xr(void){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng; }
static uint64_t wr=0x9E3779B97F4A7C15ULL; static uint64_t xw(void){ wr^=wr<<13; wr^=wr>>7; wr^=wr<<17; return wr; }
static uint64_t mulmod(uint64_t a,uint64_t b,uint64_t m){ return (uint64_t)(((unsigned __int128)a*b)%m); }
int main(int argc,char**argv){
  int p=atoi(argv[1]), j=atoi(argv[2]), ns=atoi(argv[3]); long seed=atol(argv[4]); double N=atof(argv[5]);
  rng+=seed; wr+=seed*7919;
  int fixed = (argc>6); uint64_t n0fix = fixed ? strtoull(argv[6],0,10) : 0; if(fixed) ns=1;
  uint64_t q=1; for(int i=0;i<j;i++) q*=p; uint64_t q2=q/p;
  double taus[5]={0.5,0.3,0.2,0.1,0.05};
  for(int s=0;s<ns;s++){
    uint64_t n0;
    if(fixed) n0=n0fix; else { uint64_t m; do{ m=xr()%q; } while(((m+1)%p)==0); n0=mulmod(p,m,q); }
    uint64_t P[64], P2[64];
    P[0]=1; for(int r=1;r<p;r++) P[r]=mulmod(P[r-1],(n0+r)%q,q);
    uint64_t un=((n0+p)/p)%q2;
    uint64_t Q=mulmod(P[p-1]%q2,un,q2);
    P2[0]=Q; for(int r=1;r<p;r++) P2[r]=mulmod(P2[r-1],(n0+p+r)%q2,q2);
    double s1=0,s2=0,s12=0,c1[5]={0},c2[5]={0},sb2[5]={0},sb1[5]={0}, units=0;
    double sc1=M_PI/(double)q, sc2=M_PI/(double)q2;
    for(double it=0; it<N; it++){
      uint64_t w; do{ w=xw()%q; } while(w%p==0);
      uint64_t w2=w%q2;
      double b1=1,b2=1;
      for(int r=0;r<p;r++){ b1*=fabs(cos(sc1*(double)mulmod(w,P[r],q))); b2*=fabs(cos(sc2*(double)mulmod(w2,P2[r],q2))); }
      units++; s1+=b1; s2+=b2; s12+=b1*b2;
      for(int t=0;t<5;t++){ if(b1>taus[t]){c1[t]++; sb2[t]+=b2;} if(b2>taus[t]){c2[t]++; sb1[t]+=b1;} }
    }
    double m1=s1/units, m2=s2/units;
    printf("p=%d j=%d n0_mod=%llu N=%.0f pair_ratio=%.4f |",p,j,(unsigned long long)n0,units,(s12/units)/(m1*m2));
    for(int t=0;t<5;t++) printf(" tau=%.2f: n1=%.0f r21=%.3f n2=%.0f r12=%.3f |",taus[t],c1[t],c1[t]?(sb2[t]/c1[t])/m2:0,c2[t],c2[t]?(sb1[t]/c2[t])/m1:0);
    printf("\n"); fflush(stdout);
  }
  return 0;
}
