/* twistchk.c: fine part F(x) of S_k(1,p) for every unit prefix x mod p^J:
   F(x) = sum over w = x mod p^J (w unit mod p^k) of prod over levels v < k-J of beta_v(w) at precision k-v.
   Prints max_x F(x), F at x = 1, and the number of prefixes. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
int main(int argc,char**argv){
  int p=atoi(argv[1]), k=atoi(argv[2]), J=atoi(argv[3]); int L=k-J;
  uint64_t pw[24]; pw[0]=1; for(int i=1;i<=k;i++) pw[i]=pw[i-1]*p;
  uint64_t pk=pw[k], cs[4096], u=1; int lev[4096], cnt=0, val=0;
  for(long n=2;;n++){ long m=n; int e=0; while(m%p==0){m/=p;e++;} val+=e; if(val>=L) break; u=(u*(uint64_t)(m%(long)pk))%pk; cs[cnt]=u; lev[cnt]=val; cnt++; }
  double *F=calloc(pw[J],sizeof(double));
  for(uint64_t w=1; w<pk; w++){ if(w%p==0) continue; double b=1;
    for(int i=0;i<cnt;i++){ uint64_t q=pw[k-lev[i]]; uint64_t a=(w%q)*(cs[i]%q)%q; b*=fabs(cos(M_PI*(double)a/(double)q)); }
    F[w%pw[J]]+=b; }
  double mx=0; uint64_t arg=0; for(uint64_t x=1;x<pw[J];x++) if(x%p && F[x]>mx){mx=F[x];arg=x;}
  printf("p=%d k=%d J=%d (fine levels v<%d): max over unit prefixes F=%.6f at x=%llu;  F(1)=%.6f\n",p,k,J,L,mx,(unsigned long long)arg,F[1]);
  return 0;
}
