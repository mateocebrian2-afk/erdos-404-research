/* pairtest.c: correlation of chance near-alignments at two consecutive levels in the middle regime.
   Block v starts at n0 (precision j), block v+1 at n0+p (precision j-1). After absorbing u_v into w:
   b1(w) = prod_r |cos(pi w P_r / p^j)|,  b2(w) = prod_r |cos(pi w Q P'_r / p^(j-1))|,
   P_r = prod_{s<=r}(n0+s), P'_r = prod_{s<=r}(n0+p+s), Q = P_{p-1} * unit part of (n0+p).
   Prints, for thresholds tau, E[b2 | b1 > tau] / E[b2] and E[b1 | b2 > tau] / E[b1], with counts,
   and the pair ratio E[b1 b2]/(E b1 E b2). Usage: pairtest p j nsamples seed */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t rng=88172645463325252ULL; static uint64_t xr(void){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng; }
int main(int argc,char**argv){
  int p=atoi(argv[1]), j=atoi(argv[2]), ns=atoi(argv[3]); rng+=atol(argv[4]);
  uint64_t q=1; for(int i=0;i<j;i++) q*=p; uint64_t q2=q/p;
  double taus[5]={0.5,0.3,0.2,0.1,0.05};
  for(int s=0;s<ns;s++){
    uint64_t m; do{ m=xr()%q; } while(((m+1)%p)==0); uint64_t n0=(p*m)%q;   /* no gate after block v */
    uint64_t P[64], P2[64], a1[64], a2[64];
    P[0]=1; for(int r=1;r<p;r++) P[r]=(P[r-1]*((n0+r)%q))%q;
    uint64_t un=((n0+p)/p)%q2; /* (n0+p)/p is not divisible by p */
    uint64_t Q=(P[p-1]%q2)*un%q2;
    P2[0]=Q; for(int r=1;r<p;r++) P2[r]=(P2[r-1]*((n0+p+r)%q2))%q2;
    for(int r=0;r<p;r++){a1[r]=0;a2[r]=0;}
    double s1=0,s2=0,s12=0,c1[5]={0},c2[5]={0},sb2[5]={0},sb1[5]={0}; double units=0;
    double sc1=M_PI/(double)q, sc2=M_PI/(double)q2;
    for(uint64_t w=0;w<q;w++){
      if(w%p){ double b1=1,b2=1; for(int r=0;r<p;r++){ b1*=fabs(cos(sc1*(double)a1[r])); b2*=fabs(cos(sc2*(double)a2[r])); }
        units++; s1+=b1; s2+=b2; s12+=b1*b2;
        for(int t=0;t<5;t++){ if(b1>taus[t]){c1[t]++; sb2[t]+=b2;} if(b2>taus[t]){c2[t]++; sb1[t]+=b1;} } }
      for(int r=0;r<p;r++){ a1[r]+=P[r]; if(a1[r]>=q) a1[r]-=q; a2[r]+=P2[r]; if(a2[r]>=q2) a2[r]-=q2; }
    }
    double m1=s1/units, m2=s2/units;
    printf("p=%d j=%d n0_mod=%llu pair_ratio=%.4f |",p,j,(unsigned long long)n0,(s12/units)/(m1*m2));
    for(int t=0;t<5;t++) printf(" tau=%.2f: n1=%.0f r21=%.3f n2=%.0f r12=%.3f |",taus[t],c1[t],c1[t]?(sb2[t]/c1[t])/m2:0,c2[t],c2[t]?(sb1[t]/c2[t])/m1:0);
    printf("\n"); fflush(stdout);
  }
  return 0;
}
