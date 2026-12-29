/* For S_k(a,p): per level v (block of n with v_p(n!)=v, precision j=k-v):
   m(v)  = mean over units y mod p^j of the block product  (independent-depth model uses prod m(v))
   lam(v)= max over prefixes y' mod p^(j-1) (units) of sum_{d=0..p-1} blockprod(y'+d p^(j-1));
           for the top level (j=1) the sum over units d=1..p-1.  Missing level: lam=p, m=1.
   Rigorous: S_k <= prod_v lam(v)  (sum the highest digit first, level by level).
   Also reports where the worst fibre sits: the smallest |y' u_{n0}| mod p^(j-1) phase.  Usage: depthlevels p a k */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned __int128 u128;
int main(int argc,char**argv){
  int p=atoi(argv[1]); long a=atol(argv[2]); int k=atoi(argv[3]);
  uint64_t M=1; for(int i=0;i<k;i++) M*=p;
  int cap=4096,cnt=0; int *lv=malloc(cap*sizeof(int)); uint64_t *uf=malloc(cap*8);
  uint64_t u=1; int v=0;
  for(long n=1;;n++){ long m=n; int e=0; while(m%p==0){m/=p;e++;}
    u=(uint64_t)(((u128)u*(uint64_t)(m%M))%M); v+=e; if(v>=k) break; if(n>a){ lv[cnt]=v; uf[cnt]=u; cnt++; } }
  double logI=log((double)(M-M/p)), logB=0;
  printf("p=%d a=%ld k=%d elements=%d\n",p,a,k,cnt);
  for(int L=0;L<k;L++){
    int idx[64],nb=0; for(int i=0;i<cnt;i++) if(lv[i]==L) idx[nb++]=i;
    int j=k-L; uint64_t q=1; for(int i=0;i<j;i++) q*=p; uint64_t q1=q/p;
    if(nb==0){ logB+=log((double)p); printf("  level %2d precision p^%d: no elements (gate) m=1 lam=%d\n",L,j,p); continue; }
    uint64_t uu[64]; for(int t=0;t<nb;t++) uu[t]=uf[idx[t]]%q;
    double s=0; long nu=0; double lam=0; uint64_t arg=0;
    if(j==1){ for(uint64_t y=1;y<q;y++){ double pr=1; for(int t=0;t<nb;t++){ uint64_t x=(uint64_t)(((u128)y*uu[t])%q); pr*=fabs(cos(M_PI*(double)x/(double)q)); } s+=pr; nu++; lam+=pr; } }
    else {
      #pragma omp parallel
      { double ls=0; long lnu=0; double llam=0; uint64_t larg=0;
        #pragma omp for schedule(dynamic,1024)
        for(uint64_t y0=1;y0<q1;y0++){ if(y0%p==0) continue; double fs=0;
          for(uint64_t d=0;d<(uint64_t)p;d++){ uint64_t y=y0+d*q1; double pr=1;
            for(int t=0;t<nb;t++){ uint64_t x=(uint64_t)(((u128)y*uu[t])%q); pr*=fabs(cos(M_PI*(double)x/(double)q)); }
            fs+=pr; ls+=pr; lnu++; }
          if(fs>llam){ llam=fs; larg=y0; } }
        #pragma omp critical
        { s+=ls; nu+=lnu; if(llam>lam){ lam=llam; arg=larg; } }
      }
    }
    double mv=s/nu; logI+=log(mv); logB+=log(lam);
    printf("  level %2d precision p^%d: block %d elements, m=%.4g  p*m=%.4g  lam=%.4g%s\n",L,j,nb,mv,p*mv,lam,(j>1&&lam>0.5)?"  <- near-aligned fibre":"");
  }
  printf("  model I_k=%.4g   rigorous bound prod lam=%.4g\n",exp(logI),exp(logB));
  return 0;
}
