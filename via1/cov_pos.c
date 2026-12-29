/* Counterexample search for Conjecture V1.  Window of length H below D = p^t K' (any H with H+1 < p^t):
   elements y_i(K') = prod_{s=1}^{i} (p^t K' - (H-s)) mod p^(t+c), c = v_p((H-1)!).  For each position K' in the list
   (K' = 0 is the deepest, position-free configuration; otherwise units mod p^c, taken as Kstart, Kstart+Kstep, ...),
   count the classes of Z/p^(t+c) the subset sums miss.  Exact: the first k elements are enumerated explicitly, the
   rest added by cyclic shift-OR on a bitset.
   Usage: cov_pos p t H Kstart Kstep [stop_at_first_failure] [k] [seed]; Kstart=-1: Kstep random units   (Kstart = 0 and Kstep = 0: deepest position only) */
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
static uint64_t *A,*B,*L;
static uint64_t missing(const uint64_t*e,int n,int k){
  memset(A,0,(nw+2)*8); if(k>n) k=n;
  size_t len=1; L[0]=0;
  for(int i=0;i<k;i++){ uint64_t x=e[i]%N; for(size_t q=0;q<len;q++){ uint64_t s=L[q]+x; if(s>=N) s-=N; L[len+q]=s; } len*=2; }
  for(size_t q=0;q<len;q++) A[L[q]>>6]|=(uint64_t)1<<(L[q]&63);
  uint64_t*src=A,*dst=B;
  for(int i=k;i<n;i++){ uint64_t sh=e[i]%N; if(!sh) continue; uint64_t s=N-sh;
    for(uint64_t q=0;q<nw;q++){ dst[q]=src[q]|get64(src,s); s+=64; if(s>=N) s-=N; }
    if(N&63) dst[nw-1]&=((uint64_t)1<<(N&63))-1; dst[nw]=0; uint64_t*t=src; src=dst; dst=t; }
  uint64_t cnt=0; for(uint64_t q=0;q<nw;q++) cnt+=__builtin_popcountll(src[q]); return N-cnt;
}
int main(int argc,char**argv){
  int p=atoi(argv[1]),t=atoi(argv[2]),H=atoi(argv[3]); long Ks=atol(argv[4]),Kd=atol(argv[5]);
  int stop=argc>6?atoi(argv[6]):0; int k=argc>7?atoi(argv[7]):20;
  int c=0; { long n=H-1; while(n){ n/=p; c+=n; } }
  N=1; for(int i=0;i<t+c;i++) N*=p; uint64_t Pc=1; for(int i=0;i<c;i++) Pc*=p; uint64_t pt=1; for(int i=0;i<t;i++) pt*=p;
  nw=(N+63)/64; A=calloc(nw+2,8); B=calloc(nw+2,8); L=malloc(((size_t)1<<(k<H?k:H))*8);
  if(!A||!B||!L){ fprintf(stderr,"oom\n"); return 1; }
  uint64_t e[8192]; long tested=0,failed=0; uint64_t worst=0;
  uint64_t rng=88172645463325252ULL^(uint64_t)(argc>8?atol(argv[8]):1); long nsamp=Kd;
  for(uint64_t K=(uint64_t)Ks; ; K+=(uint64_t)Kd){
    if(Ks<0){ if(nsamp--<=0) break; do{ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; K=rng%Pc; }while(K%p==0); }
    else {
    if(Kd>0 && K>=Pc) break;
    if(Kd>0 && K%p==0) continue; }
    u128 X=((u128)pt*K)%N; u128 y=1;
    for(int i=0;i<H;i++){ if(i>0){ u128 f=(X+N-((uint64_t)(H-i)%N))%N; y=y*f%N; } e[i]=(uint64_t)y; }
    uint64_t m=missing(e,H,k); tested++;
    if(m){ failed++; if(m>worst) worst=m; printf("FAIL p=%d t=%d H=%d c=%d K'=%llu missing=%llu\n",p,t,H,c,(unsigned long long)K,(unsigned long long)m); fflush(stdout); if(stop) break; }
    if(Kd==0) break;
    if(Ks<0) K=0;
  }
  printf("DONE p=%d t=%d H=%d c=%d positions=%ld failed=%ld worst=%llu\n",p,t,H,c,tested,failed,(unsigned long long)worst);
  return 0;
}
