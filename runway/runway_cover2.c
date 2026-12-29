/* Faster version of runway_cover.c (same mathematics, same output format).
   1. The subset sums of the first k elements are enumerated explicitly (2^k values) and set in the bitset.
   2. Each remaining element e is added by dst = src | rot(src, e) with pointer swapping (no memcpy).
   Usage: runway_cover2 p g w cmin cmax [k [stop_at_first_failure]]   (default k = 23; small k tests the shift path) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128;
static uint64_t N, W;
/* 64 bits of src starting at bit s, cyclic modulo N; storage bits >= N are zero and src has a zero pad word */
static inline uint64_t get64(const uint64_t*src, uint64_t s){
  uint64_t w=s>>6, b=s&63;
  uint64_t v = b ? (src[w]>>b)|(src[w+1]<<(64-b)) : src[w];
  if(s+64<=N) return v;
  uint64_t len1=N-s;                       /* 1..63 bits before the wrap; v already has zeros above them */
  uint64_t v2=src[0]; if(64-len1<64) v2&=((uint64_t)1<<(64-len1))-1;
  return v | (v2<<len1);
}
int main(int argc,char**argv){
  int p=atoi(argv[1]), g=atoi(argv[2]), w=atoi(argv[3]); long cmin=atol(argv[4]), cmax=atol(argv[5]);
  int kexp = argc>6 ? atoi(argv[6]) : 23; int stopfail = argc>7 ? atoi(argv[7]) : 0;
  int M=w-1+g; uint64_t pm=1; for(int i=0;i<M;i++) pm*=p; N=pm;
  uint64_t nw=(N+63)/64; W=nw+2;
  uint64_t *A=calloc(W,8), *B=calloc(W,8);
  if(!A||!B){fprintf(stderr,"oom\n");return 1;}
  uint64_t pg1=1; for(int i=0;i<g-1;i++) pg1*=p;
  int allok=1; long nfail=0;
  for(long c=cmin;c<cmax;c++){
    u128 j0=((u128)pg1*(uint64_t)c + (u128)N*4 - (uint64_t)w) % N;
    uint64_t E[256]; int ne=0; u128 Wfac=1, pi=1;
    for(int i=0;i<w;i++){
      u128 j=(j0+i)%N; u128 P=1;
      for(int r=0;r<p;r++){
        if(r>0) P=(P*((j*p+r)%N))%N;
        E[ne++]=(uint64_t)((((pi*Wfac)%N)*P)%N);
      }
      Wfac=(Wfac*P)%N; Wfac=(Wfac*((j+1)%N))%N; pi=(pi*p)%N;
    }
    int k = kexp<ne ? kexp : ne;
    uint64_t *src=A, *dst=B;
    memset(src,0,W*8);
    uint64_t *L=malloc(((size_t)1<<k)*8); L[0]=0; size_t len=1;
    for(int t=0;t<k;t++){ uint64_t e=E[t]%N; for(size_t i=0;i<len;i++){ uint64_t x=L[i]+e; if(x>=N) x-=N; L[len+i]=x; } len*=2; }
    for(size_t i=0;i<len;i++) src[L[i]>>6] |= (uint64_t)1<<(L[i]&63);
    free(L);
    for(int t=k;t<ne;t++){
      uint64_t e=E[t]%N;
      if(e==0) continue;
      uint64_t s=N-e;                       /* dst bit y gets src bit (y - e) mod N */
      for(uint64_t q=0;q<nw;q++){
        dst[q]=src[q]|get64(src,s);
        s+=64; if(s>=N) s-=N;
      }
      if(N&63) dst[nw-1]&=((uint64_t)1<<(N&63))-1;
      dst[nw]=0; dst[nw+1]=0;
      uint64_t*tmp=src; src=dst; dst=tmp;
    }
    uint64_t cnt=0; for(uint64_t q=0;q<nw;q++) cnt+=__builtin_popcountll(src[q]);
    int full=(cnt==N); if(!full){allok=0;nfail++;}
    printf("p=%d g=%d w=%d c=%ld: covered %llu / %llu %s\n",p,g,w,c,(unsigned long long)cnt,(unsigned long long)N,full?"FULL":"NOT FULL");
    fflush(stdout);
    if(!full && stopfail){ printf("SUMMARY p=%d g=%d w=%d: stopped at first failure c=%ld\n",p,g,w,c); return 0; }
  }
  printf("SUMMARY p=%d g=%d w=%d c in [%ld,%ld): %s (%ld not full)\n",p,g,w,cmin,cmax,allok?"ALL FULL":"SOME NOT FULL",nfail);
  return 0;
}
