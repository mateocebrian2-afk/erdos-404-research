/* Durfee's Cov(p,t,H) for windows of ANY length H, at every gate position.
   Window below D = p^t K': elements y_i(K') = prod_{s=1}^{i} (p^t K' - (H-s)) mod p^(t+c), 0 <= i < H, c = v_p((H-1)!).
   For K' = 0 (the deepest, position-free configuration) and for every unit K' mod p^c, report how many classes of
   Z/p^(t+c) the subset sums miss.  Exact bitset dynamic programme.
   Usage: cov_general p t H      Output: one line "univ=<miss> units: n_fail/n worst=<miss> minK=<K'>" */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128;
static uint64_t N, nw;
static inline uint64_t get64(const uint64_t*src,uint64_t s){
  uint64_t w=s>>6,b=s&63; uint64_t v=b?(src[w]>>b)|(src[w+1]<<(64-b)):src[w];
  if(s+64<=N) return v; uint64_t l1=N-s; uint64_t v2=src[0]; if(64-l1<64) v2&=((uint64_t)1<<(64-l1))-1; return v|(v2<<l1);
}
static uint64_t *A,*B;
static uint64_t missing(const uint64_t*e,int n){
  memset(A,0,(nw+1)*8); A[0]=1; uint64_t*src=A,*dst=B;
  for(int i=0;i<n;i++){ uint64_t sh=e[i]%N; if(!sh) continue; uint64_t s=N-sh;
    for(uint64_t q=0;q<nw;q++){ dst[q]=src[q]|get64(src,s); s+=64; if(s>=N) s-=N; }
    if(N&63) dst[nw-1]&=((uint64_t)1<<(N&63))-1; dst[nw]=0; uint64_t*t=src; src=dst; dst=t; }
  uint64_t cnt=0; for(uint64_t q=0;q<nw;q++) cnt+=__builtin_popcountll(src[q]); return N-cnt;
}
int main(int argc,char**argv){
  int p=atoi(argv[1]),t=atoi(argv[2]),H=atoi(argv[3]);
  int c=0; { long n=H-1; while(n){ n/=p; c+=n; } }
  N=1; for(int i=0;i<t+c;i++) N*=p; uint64_t Pc=1; for(int i=0;i<c;i++) Pc*=p; uint64_t pt=1; for(int i=0;i<t;i++) pt*=p;
  nw=(N+63)/64; A=calloc(nw+2,8); B=calloc(nw+2,8);
  uint64_t e[4096];
  long nfail=0,nun=0; uint64_t worst=0, univ=0; long worstK=-1;
  for(uint64_t K=0;K<Pc;K++){
    if(K>0 && K%p==0) continue;            /* K=0: deepest position; otherwise units only (exact depth t) */
    u128 X=((u128)pt*K)%N; u128 y=1;
    for(int i=0;i<H;i++){ if(i>0){ u128 f=(X+N-((uint64_t)(H-i)%N))%N; y=y*f%N; } e[i]=(uint64_t)y; }
    uint64_t m=missing(e,H);
    if(K==0){ univ=m; if(Pc==1){ nun=1; nfail=m?1:0; worst=m; } }
    else { nun++; if(m){ nfail++; } if(m>worst){ worst=m; worstK=(long)K; } }
    if(Pc==1) break;
  }
  printf("p=%d t=%d H=%d c=%d univ=%llu units: %ld/%ld fail worst=%llu at K'=%ld\n",p,t,H,c,(unsigned long long)univ,nfail,nun,(unsigned long long)worst,worstK);
  return 0;
}
