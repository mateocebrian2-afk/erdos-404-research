/* tsum.c: partial Fourier sums for a shifted start.
   Factorials n!/n0! for n >= n0 (n0 = 0 means the original start a = 1, i.e. n! for n >= 2).
   U_n = unit part, rv(n) = relative p-adic valuation. S_i = sum over units t mod p^i of
   prod_{n: rv(n) < i} |cos(pi t U_n / p^(i - rv(n)))|, computed level by level (exact).
   Prints S_1..S_L and T_L = 1 + sum S_i. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
int main(int argc,char**argv){
  int p=atoi(argv[1]); long n0=atol(argv[2]); int L=atoi(argv[3]);
  uint64_t pw[20]; pw[0]=1; for(int i=1;i<=L;i++) pw[i]=pw[i-1]*p;
  static uint64_t U[8192]; static int rv[8192]; int cnt=0; uint64_t u=1; int val=0;
  long nst = (n0==0)? 2 : n0;
  for(long n=nst;;n++){
    long m=n; int e=0;
    if(!(n0>0 && n==n0)){ while(m%p==0){m/=p;e++;} val+=e; u=(u*(uint64_t)(m%(long)pw[L]))%pw[L]; }
    if(val>=L) break; U[cnt]=u; rv[cnt]=val; cnt++;
  }
  double T=1; printf("n0=%ld",n0);
  for(int k=1;k<=L;k++){
    double *prev=NULL, Mprev=0;
    for(int j=1;j<=k;j++){            /* level with relative valuation v = k-j, precision j */
      int v=k-j; uint64_t q=pw[j], qp=pw[j-1], c[64], a[64]; int nc=0;
      for(int i=0;i<cnt;i++) if(rv[i]==v) c[nc++]=U[i]%q;
      double *cur=(j<k)? malloc(sizeof(double)*q):NULL, M=0, sc=M_PI/(double)q;
      for(int i=0;i<nc;i++) a[i]=0;
      for(uint64_t w=0;w<q;w++){
        if(w%p){ double b=1; for(int i=0;i<nc;i++) { double cc=cos(sc*(double)a[i]); b*=0.5+0.5*cc*cc; }
          double t=((j==1)?1.0:prev[w%qp])*b; M+=t; if(cur) cur[w]=t; }
        for(int i=0;i<nc;i++){ a[i]+=c[i]; if(a[i]>=q) a[i]-=q; }
      }
      if(prev) free(prev); prev=cur; Mprev=M;
    }
    T+=Mprev; printf(" S%d=%.6e",k,Mprev);
  }
  printf(" T=%.6f\n",T); return 0;
}
