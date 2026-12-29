/* Rigorous monotone bound for block means.  With |cos(pi x)| = (2/pi) sum_m c'_m e(mx), c'_0=1, |c'_m| = a_m = 1/(4m^2-1),
   m_j(n0) <= (2/pi)^p * R_j(n0),  R_j(n0) = sum_{m: p^(j-1) | sum m_r P_r} prod a_{m_r}
          = p^-(j-1) * sum_{t mod p^(j-1)} prod_r G(t P_r / p^(j-1)),   G(x) = 2 - (pi/2)|sin(pi x)|.
   R_{j+1}(n0) <= R_j(n0) (nested relation sets, positive weights) and R_j depends on n0 mod p^(j-1) only.
   So max_{n0} R_{j0} bounds m_j(n0)/(2/pi)^p for every block and every j >= j0.
   Modes:  ex p j0   (all classes n0 = p*i mod p^(j0-1));   lev0 p j0 a  (first block n=a+1..p-1, P = n!) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
int main(int argc,char**argv){
  const char*mode=argv[1]; int p=atoi(argv[2]); int j0=atoi(argv[3]);
  uint64_t Q=1; for(int i=0;i<j0-1;i++) Q*=p;            /* modulus p^(j0-1) */
  double *gt=malloc(Q*sizeof(double)); for(uint64_t x=0;x<Q;x++) gt[x]=2.0-(M_PI/2)*fabs(sin(M_PI*(double)x/(double)Q));
  uint64_t P[64]; int np;
  if(!strcmp(mode,"ex")){
    double mx=-1; uint64_t amx=0; uint64_t ncl = (Q>=(uint64_t)p)? Q/p : 1;
    for(uint64_t i=0;i<ncl;i++){ uint64_t n0=(uint64_t)p*i; np=p; P[0]=1%Q;
      for(int r=1;r<p;r++) P[r]=(uint64_t)(((unsigned __int128)P[r-1]*((n0+r)%Q))%Q);
      double s=0;
      #pragma omp parallel for reduction(+:s) schedule(static)
      for(uint64_t t=0;t<Q;t++){ double pr=1; for(int r=0;r<np;r++) pr*=gt[(uint64_t)(((unsigned __int128)t*P[r])%Q)]; s+=pr; }
      double R=s/(double)Q; if(R>mx){mx=R;amx=n0;} }
    printf("p=%d j0=%d (mod p^%d, %llu classes): max_n0 R=%.6f at n0=%llu  => m_j(n0) <= %.4f (2/pi)^p for all blocks, all j>=%d\n",
      p,j0,j0-1,(unsigned long long)ncl,mx,(unsigned long long)amx,mx,j0);
  } else { int a=atoi(argv[4]); np=0; uint64_t f=1;
    for(int n=1;n<p;n++){ f=(uint64_t)(((unsigned __int128)f*n)%Q); if(n>a) P[np++]=f; }
    double s=0;
    #pragma omp parallel for reduction(+:s) schedule(static)
    for(uint64_t t=0;t<Q;t++){ double pr=1; for(int r=0;r<np;r++) pr*=gt[(uint64_t)(((unsigned __int128)t*P[r])%Q)]; s+=pr; }
    printf("p=%d j0=%d first block n=%d..%d: R=%.6f  => m_j <= %.6g for all j>=%d\n",p,j0,a+1,p-1,s/(double)Q,s/(double)Q*pow(2/M_PI,np),j0);
  }
  return 0;
}
