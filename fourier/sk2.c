/* S_k(a,p) = sum over units w mod p^k of prod_{a<n, v_p(n!)<k} |cos(pi * (w*n! mod p^k)/p^k)|
   Usage: sk p a kmax */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static int vfact(long n,int p){int s=0;while(n){n/=p;s+=n;}return s;}
int main(int argc,char**argv){
  int p=atoi(argv[1]); long a=atol(argv[2]); int kmax=atoi(argv[3]);
  for(int k=1;k<=kmax;k++){
    uint64_t M=1; for(int i=0;i<k;i++) M*=p;
    /* elements: n>a with v(n!)<k */
    long N=a+1; while(vfact(N,p)<k) N++;
    int cnt=N-(a+1);
    uint64_t *e=malloc(sizeof(uint64_t)*(cnt+1));
    unsigned __int128 f=1; for(long i=1;i<=a;i++) f=(f*i)%M;
    for(long n=a+1;n<N;n++){ f=(f*n)%M; e[n-a-1]=(uint64_t)f; }
    double S=0, Smax=0;
    for(uint64_t w=1;w<M;w++){
      if(w%p==0) continue;
      double prod=1;
      for(int i=0;i<cnt;i++){
        uint64_t x=(uint64_t)(((unsigned __int128)w*e[i])%M);
        {double c=cos(M_PI*(double)x/(double)M); prod*=c*c;}
        if(prod<1e-300) break;
      }
      S+=prod; if(prod>Smax) Smax=prod;
    }
    printf("p=%d a=%ld k=%d elements=%d S2_k=%.6g  max_w=%.4g\n",p,a,k,cnt,S,Smax);
    fflush(stdout); free(e);
  }
  return 0;
}
