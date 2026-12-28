/* For p,a,k: find the top characters w (units mod p^k) by product prod_n |cos(pi w n!/p^k)|,
   and print, for each, the per-block products (blocks = equal v_p(n!)), from shallow (top) to deep. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static int vfact(long n,int p){int s=0;while(n){n/=p;s+=n;}return s;}
int main(int argc,char**argv){
  int p=atoi(argv[1]); long a=atol(argv[2]); int k=atoi(argv[3]); int top=atoi(argv[4]);
  uint64_t M=1; for(int i=0;i<k;i++) M*=p;
  long N=a+1; while(vfact(N,p)<k) N++;
  int cnt=N-(a+1); uint64_t e[4096]; int lev[4096];
  unsigned __int128 f=1; for(long i=1;i<=a;i++) f=(f*i)%M;
  for(long n=a+1;n<N;n++){ f=(f*n)%M; e[n-a-1]=(uint64_t)f; lev[n-a-1]=vfact(n,p);}
  double best[64]; uint64_t bw[64]; for(int i=0;i<top;i++){best[i]=-1;bw[i]=0;}
  for(uint64_t w=1;w<M;w++){ if(w%p==0) continue;
    double prod=1; for(int i=0;i<cnt;i++){ uint64_t x=(uint64_t)(((unsigned __int128)w*e[i])%M); prod*=fabs(cos(M_PI*(double)x/(double)M)); if(prod<best[top-1]) break;}
    if(prod>best[top-1]){ int j=top-1; while(j>0&&best[j-1]<prod){best[j]=best[j-1];bw[j]=bw[j-1];j--;} best[j]=prod;bw[j]=w;}
  }
  printf("p=%d a=%ld k=%d  p^k*max=%.4f\n",p,a,k,best[0]*(double)M);
  for(int t=0;t<top;t++){ uint64_t w=bw[t];
    long long ws = (w> M/2)? (long long)w-(long long)M : (long long)w;
    printf("w=%lld prod=%.3g  blocks(level:prod):",ws,best[t]);
    for(int L=k-1;L>=0;L--){ double bp=1; int any=0; for(int i=0;i<cnt;i++) if(lev[i]==L){any=1; uint64_t x=(uint64_t)(((unsigned __int128)w*e[i])%M); bp*=fabs(cos(M_PI*(double)x/(double)M));}
      if(any) printf(" %d:%.2f",L,bp);}
    printf("\n");}
  return 0;
}
