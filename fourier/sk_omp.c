/* Same as sk.c but parallel and single k. Usage: sk_omp p a k */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static int vfact(long n,int p){int s=0;while(n){n/=p;s+=n;}return s;}
int main(int argc,char**argv){
  int p=atoi(argv[1]); long a=atol(argv[2]); int k=atoi(argv[3]);
  uint64_t M=1; for(int i=0;i<k;i++) M*=p;
  long N=a+1; while(vfact(N,p)<k) N++;
  int cnt=N-(a+1);
  uint64_t *e=malloc(sizeof(uint64_t)*(cnt+1));
  unsigned __int128 f=1; for(long i=1;i<=a;i++) f=(f*i)%M;
  for(long n=a+1;n<N;n++){ f=(f*n)%M; e[n-a-1]=(uint64_t)f; }
  double S=0, Smax=0; double invM=1.0/(double)M;
  #pragma omp parallel for reduction(+:S) reduction(max:Smax) schedule(dynamic,4096)
  for(uint64_t w=1;w<M;w++){
    if(w%p==0) continue;
    double prod=1;
    for(int i=0;i<cnt;i++){
      uint64_t x=(uint64_t)(((unsigned __int128)w*e[i])%M);
      prod*=fabs(cos(M_PI*(double)x*invM));
      if(prod<1e-30) {prod=0; break;}
    }
    S+=prod; if(prod>Smax) Smax=prod;
  }
  printf("p=%d a=%ld k=%d elements=%d S_k=%.6g max_w=%.4g (terms below 1e-30 dropped)\n",p,a,k,cnt,S,Smax);
  return 0;
}
