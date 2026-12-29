/* Exact M(a,2) by exhaustive breadth-first search over all on-track states (C version of bfs2.py, same algorithm).
   State at N = 2j: U = T_N / 2^{v(N!)} mod 2^R, R = H - v(N!); O = odd part of N! mod 2^R (shared).
   Block j adds O*s, s in {0, 1, 2j+1, 2j+2}; gate depth d = 1 + v(j+1).  On track iff low d bits of U + O*s vanish;
   otherwise the set is finished with value v(N!) + v2(U + O*s).  Usage: bfs2 a H [report_every]
   Output: "M(a,2) = value" (population died out) or "M(a,2) >= ..." (precision H exhausted). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128;
static int nw;                      /* words per state at current precision */
static uint64_t *cur,*nxt; static size_t ncur,nnxt,capc,capx;
static uint32_t *htab; static size_t hcap;
static uint64_t hashw(const uint64_t*x,int n){uint64_t h=1469598103934665603ULL; for(int i=0;i<n;i++){h^=x[i]; h*=1099511628211ULL; h^=h>>29;} return h;}
static void mask_top(uint64_t*x,int R){ int n=(R+63)/64; if(R%64) x[n-1]&=((uint64_t)1<<(R%64))-1; }
static void mulsmall(uint64_t*dst,const uint64_t*src,uint64_t m,int R){ int n=(R+63)/64; u128 c=0; for(int i=0;i<n;i++){ u128 t=(u128)src[i]*m+c; dst[i]=(uint64_t)t; c=t>>64;} mask_top(dst,R); }
int main(int argc,char**argv){
  long a=atol(argv[1]); long H=atol(argv[2]); long rep=argc>3?atol(argv[3]):0;
  long j=a/2; long vN=0; for(long m=2;m<=2*j;m++){ long t=m; while(t%2==0){vN++;t/=2;} }
  long R=H-vN; nw=(R+63)/64;
  uint64_t *O=calloc(nw+1,8), *Os[4]; for(int k=0;k<4;k++) Os[k]=calloc(nw+1,8);
  O[0]=1; for(long m=2;m<=2*j;m++){ long t=m; while(t%2==0) t/=2; mulsmall(O,O,(uint64_t)t,R); }
  capc=capx=(size_t)1024*nw*8; cur=calloc(capc,1); nxt=calloc(capx,1); ncur=1; /* state 0; capacities in bytes */
  long best=-1; size_t maxpop=1; long blocks=0;
  uint64_t *x=calloc(nw+2,8);
  while(ncur>0){
    long t=j+1; int h=0; while(t%2==0){h++;t/=2;} int d=1+h;
    if(R<=d+1){ printf("M(%ld,2) >= %ld  (precision H=%ld exhausted at block %ld, population %zu, best finished value %ld)\n",a,vN,H,blocks,ncur,best); return 0; }
    uint64_t sv[4]={0,1,(uint64_t)(2*j+1),(uint64_t)(2*j+2)};
    for(int k=0;k<4;k++) mulsmall(Os[k],O,sv[k],R);
    long R2=R-d; int nw2=(R2+63)/64;
    /* hash table for the next generation */
    size_t want=4*ncur+16; if(want>hcap){ free(htab); hcap=1; while(hcap<want) hcap<<=1; htab=malloc(hcap*4);} memset(htab,0xff,hcap*4);
    nnxt=0;
    for(size_t i=0;i<ncur;i++){
      uint64_t *U=cur+i*nw; int par=U[0]&1;
      int ks[2]; int nk;
      if(blocks==0){ if(a%2==0){ks[0]=1;ks[1]=3;nk=2;} else {ks[0]=2;nk=1;} }
      else if(par==0){ks[0]=0;ks[1]=3;nk=2;} else {ks[0]=1;ks[1]=2;nk=2;}
      for(int q=0;q<nk;q++){
        const uint64_t*A=Os[ks[q]]; uint64_t c=0;
        for(int w=0;w<nw;w++){ u128 s=(u128)U[w]+A[w]+c; x[w]=(uint64_t)s; c=(uint64_t)(s>>64);} mask_top(x,R);
        uint64_t low=x[0]&(((uint64_t)1<<d)-1);
        if(low==0){
          /* shift right by d into nxt slot */
          if((nnxt+1)*(size_t)nw2*8>capx){ capx*=2; nxt=realloc(nxt,capx); if(!nxt){fprintf(stderr,"oom\n");return 1;} } 
          uint64_t *y=nxt+nnxt*nw2;
          for(int w=0;w<nw2;w++){ uint64_t lo=x[w]>>d, hi=(w+1<nw)? (x[w+1]<<(64-d)) : 0; y[w]=lo|hi; }
          mask_top(y,R2);
          uint64_t hv=hashw(y,nw2); size_t pos=hv&(hcap-1); int dup=0;
          while(htab[pos]!=0xffffffffu){ if(memcmp(nxt+(size_t)htab[pos]*nw2,y,nw2*8)==0){dup=1;break;} pos=(pos+1)&(hcap-1); }
          if(!dup){ htab[pos]=(uint32_t)nnxt; nnxt++; }
        } else {
          long val=vN+__builtin_ctzll(low); if(val>best) best=val;
        }
      }
    }
    uint64_t f=(uint64_t)(2*j+1)*(uint64_t)t; mulsmall(O,O,f,R2);
    vN+=d; R=R2; nw=nw2; j++; blocks++;
    uint64_t*tmp=cur; cur=nxt; nxt=tmp; size_t tc=capc; capc=capx; capx=tc; ncur=nnxt; if(ncur>maxpop) maxpop=ncur;
    if(rep && blocks%rep==0){ fprintf(stderr,"  block %ld v(N!)=%ld population=%zu best=%ld\n",blocks,vN,ncur,best); }
  }
  printf("M(%ld,2) = %ld  (exhaustive; max population %zu, %ld blocks)\n",a,best,maxpop,blocks);
  return 0;
}
