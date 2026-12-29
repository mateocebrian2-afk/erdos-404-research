/* Position-free (two-dimensional) coverage for deep-gate windows.
   Window of length H below a gate at X = p^t K':  n!/(X-H)! = sigma_i + X tau_i  (mod p^(t+c)), c = v_p((H-1)!),
   exact when t >= c.  Here we test whether the subset sums of the VECTORS (sigma_i mod p^(t+c), tau_i mod p^c)
   cover the whole group Z/p^(t+c) x Z/p^c.  If they do, Cov(p,t,H) holds for every unit K' at once.
   Exact bitset dynamic programme.  Usage: twod_cover p t H [k_explicit] */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128;
static uint64_t R, nwr;
static inline uint64_t get64(const uint64_t*src, uint64_t s){   /* 64 bits of a row from bit s, cyclic mod R */
  uint64_t w=s>>6, b=s&63;
  uint64_t v = b ? (src[w]>>b)|(src[w+1]<<(64-b)) : src[w];
  if(s+64<=R) return v;
  uint64_t len1=R-s; uint64_t v2=src[0]; if(64-len1<64) v2&=((uint64_t)1<<(64-len1))-1;
  return v|(v2<<len1);
}
int main(int argc,char**argv){
  int p=atoi(argv[1]), t=atoi(argv[2]), H=atoi(argv[3]); int kexp=argc>4?atoi(argv[4]):23;
  int c=0; { long n=H-1; while(n){ n/=p; c+=n; } }
  uint64_t M=1; for(int i=0;i<t+c;i++) M*=p;  uint64_t Pc=1; for(int i=0;i<c;i++) Pc*=p;
  R=M; nwr=(R+63)/64+1;
  uint64_t sg[512], ta[512]; u128 s0=1,s1=0; sg[0]=1; ta[0]=0;
  for(int i=1;i<H;i++){ uint64_t k=H-i; u128 n0=(M-(k%M))%M*s0%M; u128 n1=(s0+(M-(k%M))%M*s1)%M; s0=n0; s1=n1; sg[i]=(uint64_t)s0; ta[i]=(uint64_t)(s1%Pc); }
  size_t rowsz=nwr*8; uint64_t *A=calloc(Pc*nwr,8), *B=calloc(Pc*nwr,8);
  if(!A||!B){ fprintf(stderr,"oom\n"); return 1; }
  int k = kexp<H?kexp:H;
  /* explicit enumeration of the first k vectors */
  size_t L=(size_t)1<<k; uint64_t *xa=malloc(L*8), *xb=malloc(L*8); xa[0]=0; xb[0]=0; size_t len=1;
  for(int i=0;i<k;i++){ for(size_t q=0;q<len;q++){ uint64_t a=xa[q]+sg[i]; if(a>=M) a-=M; uint64_t b=xb[q]+ta[i]; if(b>=Pc) b-=Pc; xa[len+q]=a; xb[len+q]=b; } len*=2; }
  for(size_t q=0;q<len;q++){ uint64_t *row=A+xb[q]*nwr; row[xa[q]>>6] |= (uint64_t)1<<(xa[q]&63); }
  free(xa); free(xb);
  uint64_t *src=A,*dst=B; uint64_t nw=(R+63)/64;
  for(int i=k;i<H;i++){
    uint64_t sh=sg[i]%M, tb=ta[i]%Pc;
    for(uint64_t bp=0;bp<Pc;bp++){
      uint64_t bs=(bp+Pc-tb)%Pc; const uint64_t*sr=src+bs*nwr; const uint64_t*own=src+bp*nwr; uint64_t*dr=dst+bp*nwr;
      if(sh==0){ for(uint64_t q=0;q<nw;q++) dr[q]=own[q]|sr[q]; }
      else { uint64_t s=R-sh; for(uint64_t q=0;q<nw;q++){ dr[q]=own[q]|get64(sr,s); s+=64; if(s>=R) s-=R; } }
      if(R&63) dr[nw-1]&=((uint64_t)1<<(R&63))-1; dr[nw]=0;
    }
    uint64_t*tmp=src; src=dst; dst=tmp;
  }
  uint64_t tot=0, minrow=(uint64_t)-1;
  for(uint64_t b=0;b<Pc;b++){ uint64_t cnt=0; const uint64_t*row=src+b*nwr; for(uint64_t q=0;q<nw;q++) cnt+=__builtin_popcountll(row[q]); tot+=cnt; if(cnt<minrow) minrow=cnt; }
  printf("p=%d t=%d H=%d c=%d: group Z/p^%d x Z/p^%d (%llu elements): covered %llu, missing %llu, fullest-row deficit %llu  -> %s\n",
         p,t,H,c,t+c,c,(unsigned long long)(M*Pc),(unsigned long long)tot,(unsigned long long)(M*Pc-tot),(unsigned long long)(M-minrow), tot==M*Pc?"FULL":"NOT FULL");
  return 0;
}
