/* Rigorous check: does a runway of w blocks below a gate of depth g always cover?
   Blocks j0, j0+1, ..., j0+w-1 with j0 = p^(g-1)*c - w, c in [cmin, cmax).  Normalised elements
     E_{i,r} = p^i * prod_{i'<i} [P_{p-1}(j0+i') (j0+i'+1)] * P_r(j0+i)  mod p^M,  M = w-1+g,
   where P_r(j) = prod_{t=1}^r (j p + t).  Since n!/(j0 p)! equals E_{i,r} for n = (j0+i)p + r, the runway passes
   the gate from EVERY incoming state iff the subset sums of the E_{i,r} cover Z/p^M.  Exact bitset dynamic programming.
   Usage: runway_cover p g w cmin cmax */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128;
static uint64_t N; static uint64_t W;
static inline int getbit(const uint64_t*a,uint64_t i){return (a[i>>6]>>(i&63))&1;}
/* dst[d .. d+len) |= src[s .. s+len)  (bit ranges, no wrap) */
static void or_range(uint64_t*dst,uint64_t d,const uint64_t*src,uint64_t s,uint64_t len){
  while(len>0){
    uint64_t dw=d>>6, db=d&63; uint64_t take=64-db; if(take>len) take=len;
    /* read 'take' bits from src starting at s */
    uint64_t sw=s>>6, sb=s&63; uint64_t v=src[sw]>>sb; if(sb && sb+take>64) v|=src[sw+1]<<(64-sb);
    if(take<64) v&=((uint64_t)1<<take)-1;
    dst[dw]|=v<<db;
    d+=take; s+=take; len-=take;
  }
}
int main(int argc,char**argv){
  int p=atoi(argv[1]), g=atoi(argv[2]), w=atoi(argv[3]); long cmin=atol(argv[4]), cmax=atol(argv[5]);
  int M=w-1+g; uint64_t pm=1; for(int i=0;i<M;i++) pm*=p; N=pm; W=(N+63)/64+1;
  uint64_t *R=malloc(W*8), *old=malloc(W*8);
  if(!R||!old){fprintf(stderr,"oom\n");return 1;}
  uint64_t pg1=1; for(int i=0;i<g-1;i++) pg1*=p;
  int allok=1; long nfail=0;
  for(long c=cmin;c<cmax;c++){
    /* j0 mod p^(M-1) suffices; use j0 = p^(g-1)*c - w taken mod p^M (as nonnegative) */
    u128 j0=( (u128)pg1*(uint64_t)c + (u128)N*4 - (uint64_t)w ) % N;
    uint64_t E[256]; int ne=0; u128 Wfac=1, pi=1;
    for(int i=0;i<w;i++){
      u128 j=(j0+i)%N; u128 P=1;
      for(int r=0;r<p;r++){
        if(r>0) P = (P * ((j*p + r)%N)) % N;
        E[ne++] = (uint64_t)((((pi*Wfac)%N)*P)%N);
      }
      /* update: Wfac *= P_{p-1}(j) * (j+1) ; pi *= p */
      Wfac = (Wfac * P) % N; Wfac = (Wfac * ((j+1)%N)) % N; pi = (pi*p)%N;
    }
    memset(R,0,W*8); R[0]=1;
    for(int t=0;t<ne;t++){
      uint64_t e=E[t]%N; if(e==0) continue;
      memcpy(old,R,W*8);
      or_range(R,e,old,0,N-e);       /* x -> x+e for x < N-e */
      or_range(R,0,old,N-e,e);       /* x -> x+e-N for x >= N-e */
    }
    /* count */
    uint64_t cnt=0; for(uint64_t i=0;i<N/64;i++) cnt+=__builtin_popcountll(R[i]);
    for(uint64_t i=(N/64)*64;i<N;i++) cnt+=getbit(R,i);
    int full=(cnt==N);
    if(!full){allok=0; nfail++;}
    printf("p=%d g=%d w=%d c=%ld: covered %llu / %llu %s\n",p,g,w,c,(unsigned long long)cnt,(unsigned long long)N, full?"FULL":"NOT FULL");
    fflush(stdout);
  }
  printf("SUMMARY p=%d g=%d w=%d c in [%ld,%ld): %s (%ld not full)\n",p,g,w,cmin,cmax,allok?"ALL FULL":"SOME NOT FULL",nfail);
  return 0;
}
