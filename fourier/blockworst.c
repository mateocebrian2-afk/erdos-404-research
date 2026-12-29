/* blockworst.c: for a block start n0 (multiple of p) and precision j, the worst fibre sum
   lambda_j(n0) = max over unit prefixes x mod p^(j-1) of sum_{d<p} prod_{r<p} |cos(pi (x+d p^(j-1)) P_r / p^j)|,
   P_r = prod_{s<=r} (n0+s) mod p^j (the block's unit parts up to a common unit, which only permutes prefixes).
   Also: mean fibre sum and the fraction of prefixes with fibre sum > 1/2.
   Usage: blockworst p j nsamples seed [n0]   (n0 given: single run; otherwise random n0) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t rng=88172645463325252ULL; static uint64_t xr(void){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng; }
int main(int argc,char**argv){
  int p=atoi(argv[1]), j=atoi(argv[2]), ns=atoi(argv[3]); rng+=atol(argv[4]);
  uint64_t q=1; for(int i=0;i<j;i++) q*=p; uint64_t qp=q/p;
  double *Psi=malloc(sizeof(double)*qp);
  for(int s=0;s<ns;s++){
    uint64_t n0 = (argc>5)? (uint64_t)atoll(argv[5]) % q : (p*(xr()%qp))%q;
    uint64_t P[64], a[64]; P[0]=1; for(int r=1;r<p;r++) P[r]=(P[r-1]*((n0+r)%q))%q;
    for(uint64_t x=0;x<qp;x++) Psi[x]=0;
    for(int r=0;r<p;r++) a[r]=0;
    double sc=M_PI/(double)q;
    for(uint64_t w=0;w<q;w++){
      if(w%p){ double b=1; for(int r=0;r<p;r++) b*=fabs(cos(sc*(double)a[r])); Psi[w%qp]+=b; }
      for(int r=0;r<p;r++){ a[r]+=P[r]; if(a[r]>=q) a[r]-=q; }
    }
    double mx=0, mean=0; long big=0, cnt=0;
    for(uint64_t x=0;x<qp;x++) if(x%p){ cnt++; mean+=Psi[x]; if(Psi[x]>mx) mx=Psi[x]; if(Psi[x]>0.5) big++; }
    printf("p=%d j=%d n0_mod=%llu lambda=%.5f mean=%.5f frac_gt_half=%.2e\n",p,j,(unsigned long long)n0,mx,mean/cnt,(double)big/cnt);
    if(argc>5) break;
  }
  return 0;
}
