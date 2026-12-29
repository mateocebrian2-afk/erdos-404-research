/* For S_k(1,p): per level v, block value b_v(w) (product over the block).  Pointwise b_v <= tau + 1[b_v>tau], hence
   prod_v b_v <= prod_v (tau + 1_{A_v}).  Compare E[prod (tau+1_A)] (exact joint counts) with prod (tau + mu_v) (independent
   superlevel events), and report the largest joint-count excess over independence for pairs of levels.  Usage: trunc p k tau */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned __int128 u128;
int main(int argc,char**argv){
  int p=atoi(argv[1]),k=atoi(argv[2]); double tau=atof(argv[3]);
  uint64_t M=1; for(int i=0;i<k;i++) M*=p;
  int cnt=0; int lv[4096]; uint64_t ff[4096]; uint64_t f=1; int v=0;
  for(long n=1;;n++){ long m=n; int e=0; while(m%p==0){m/=p;e++;} v+=e; f=(uint64_t)(((u128)f*(uint64_t)(n%M))%M); if(v>=k) break; if(n>1){lv[cnt]=v; ff[cnt]=f; cnt++;} }
  double E_trunc=0, S=0; double mu[64]={0}; double pair[64][64]={{0}}; long nu=0;
  #pragma omp parallel
  { double le=0, ls=0; double lmu[64]={0}; static double dummy; double lpair[64][64]; for(int a=0;a<64;a++) for(int b=0;b<64;b++) lpair[a][b]=0; long lnu=0;
    #pragma omp for schedule(static)
    for(uint64_t w=1;w<M;w++){ if(w%p==0) continue; double b[64]; for(int L=0;L<k;L++) b[L]=1;
      for(int i=0;i<cnt;i++){ uint64_t x=(uint64_t)(((u128)w*ff[i])%M); b[lv[i]]*=fabs(cos(M_PI*(double)x/(double)M)); }
      double prt=1, prs=1; int A[64];
      for(int L=0;L<k;L++){ A[L]=b[L]>tau; prs*=b[L]; prt*=(tau+A[L]); if(A[L]) lmu[L]+=1; }
      for(int a=0;a<k;a++) if(A[a]) for(int c=a+1;c<k;c++) if(A[c]) lpair[a][c]+=1;
      le+=prt; ls+=prs; lnu++; }
    #pragma omp critical
    { E_trunc+=le; S+=ls; nu+=lnu; for(int L=0;L<k;L++) mu[L]+=lmu[L]; for(int a=0;a<k;a++) for(int c=0;c<k;c++) pair[a][c]+=lpair[a][c]; }
  }
  double prod_ind=1; for(int L=0;L<k;L++){ mu[L]/=nu; prod_ind*=(tau+mu[L]); }
  double worst=0; int wa=-1,wc=-1;
  for(int a=0;a<k;a++) for(int c=a+1;c<k;c++){ double pj=pair[a][c]/nu; double r= (mu[a]>0&&mu[c]>0)? pj/(mu[a]*mu[c]) : 0; if(r>worst){worst=r;wa=a;wc=c;} }
  printf("p=%d k=%d tau=%g  S_k=%.4g  bound phi*E[prod(tau+1_A)]=%.4g  independent-events value phi*prod(tau+mu)=%.4g  ratio=%.3f  worst pair excess P(Aa&Ac)/(mu_a mu_c)=%.3f (levels %d,%d)\n",
    p,k,tau,S,(double)nu*E_trunc/nu*1.0*(double)nu/(double)nu* (double)nu/ (double)nu * ((double)nu)/((double)nu) * (double)nu / (double)nu * 1 * ((double)nu>0? (double)nu/(double)nu:1) * ((double)(M-M/p))/(double)nu * 1.0, (double)(M-M/p)*prod_ind, (E_trunc/nu)/prod_ind, worst, wa, wc);
  printf("   mu_v:"); for(int L=0;L<k;L++) printf(" %.4f",mu[L]); printf("\n");
  return 0;
}
