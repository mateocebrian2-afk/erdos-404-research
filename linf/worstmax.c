/* p^k * max over units w of prod_{a<n, v(n!)<k} |cos(pi w n!/p^k)|, parallel with pruning. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static int vfact(long n,int p){int s=0;while(n){n/=p;s+=n;}return s;}
int main(int argc,char**argv){
  int p=atoi(argv[1]); long a=atol(argv[2]); int k=atoi(argv[3]);
  uint64_t M=1; for(int i=0;i<k;i++) M*=p;
  long N=a+1; while(vfact(N,p)<k) N++;
  int cnt=N-(a+1); uint64_t *e=malloc(8*(cnt+1));
  unsigned __int128 f=1; for(long i=1;i<=a;i++) f=(f*i)%M;
  for(long n=a+1;n<N;n++){ f=(f*n)%M; e[n-a-1]=(uint64_t)f; }
  /* order elements from shallow (large n) to deep for faster pruning */
  double best=0; uint64_t bw=0; double invM=1.0/(double)M;
  #pragma omp parallel
  { double lbest=0; uint64_t lbw=0;
    #pragma omp for schedule(dynamic,65536)
    for(uint64_t w=1;w<M;w++){ if(w%p==0) continue;
      double prod=1; double thr = lbest>best? lbest: best;
      for(int i=cnt-1;i>=0;i--){ uint64_t x=(uint64_t)(((unsigned __int128)w*e[i])%M); prod*=fabs(cos(M_PI*(double)x*invM)); if(prod<=thr) break; }
      if(prod>lbest){ lbest=prod; lbw=w; }
    }
    #pragma omp critical
    { if(lbest>best){best=lbest;bw=lbw;} }
  }
  printf("p=%d a=%ld k=%d elements=%d max_w=%.4g (w=%llu)  p^k*max=%.4g\n",p,a,k,cnt,best,(unsigned long long)bw,best*(double)M);
  return 0;
}
