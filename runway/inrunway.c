/* Starting points inside a runway, p = 13.  Let D = c*13^g (13 does not divide c), w = w(g), L = D - 13w, and let the
   least element a = L + t0 lie in the runway.  The set starts with a!, may use any n! with a < n < D, and must be on track
   at D:  E_{t0} + sum_{t in X} E_t = 0 mod 13^M  (E_t = (L+t)!/L!, M = w-1+g, X a subset of (t0, 13w)).
   Exhaustive meet-in-the-middle over X.  Output per (c mod 13^(w-1), t0): PASS, or the largest k < M reachable
   (then M(a,13) = v(L!) + k exactly, by Fact 0).   Usage: inrunway g w */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128;
static uint64_t MOD;
static int cmpu(const void*x,const void*y){uint64_t a=*(const uint64_t*)x,b=*(const uint64_t*)y; return a<b?-1:a>b;}
static int has(const uint64_t*arr,size_t n,uint64_t key){ size_t lo=0,hi=n; while(lo<hi){size_t m=(lo+hi)/2; if(arr[m]<key) lo=m+1; else hi=m;} return lo<n && arr[lo]==key; }
static size_t sums(const uint64_t*e,int n,uint64_t mod,uint64_t*out){ out[0]=0; size_t len=1; for(int i=0;i<n;i++){ for(size_t k=0;k<len;k++){ uint64_t s=out[k]+e[i]%mod; if(s>=mod) s-=mod; out[len+k]=s;} len*=2;} return len; }
int main(int argc,char**argv){
  int p=13,g=atoi(argv[1]),w=atoi(argv[2]); int M=w-1+g; uint64_t N=1; for(int i=0;i<M;i++) N*=p; MOD=N;
  uint64_t pg1=1; for(int i=0;i<g-1;i++) pg1*=p; long ncfg=1; for(int i=0;i<w-1;i++) ncfg*=p;
  uint64_t *A=malloc(((size_t)1<<20)*8), *B=malloc(((size_t)1<<20)*8), *Ar=malloc(((size_t)1<<20)*8);
  long npass=0,nfail=0;
  for(long c=0;c<ncfg;c++){
    if(ncfg>1 && c%p==0) continue;              /* exact depth g only */
    if(ncfg==1) c=1;
    u128 j0=((u128)pg1*(uint64_t)c + (u128)N*4 - (uint64_t)w) % N;
    uint64_t E[64]; int ne=0; u128 Wf=1,pi=1;
    for(int i=0;i<w;i++){ u128 j=(j0+i)%N; u128 P=1;
      for(int r=0;r<p;r++){ if(r>0) P=(P*((j*p+r)%N))%N; E[ne++]=(uint64_t)((((pi*Wf)%N)*P)%N); }
      Wf=(Wf*P)%N; Wf=(Wf*((j+1)%N))%N; pi=(pi*p)%N; }
    for(int t0=0;t0<ne;t0++){
      int n=ne-1-t0; int na=n/2, nb=n-na; const uint64_t*e=E+t0+1;
      uint64_t target=(N-E[t0]%N)%N;
      int kbest=-1;
      for(int k=M;k>=0;k--){
        uint64_t mk=1; for(int i=0;i<k;i++) mk*=p;
        size_t la=sums(e,na,mk,A); qsort(A,la,8,cmpu);
        size_t lb=sums(e+na,nb,mk,B);
        int found=0; uint64_t tk=target%mk;
        for(size_t q=0;q<lb&&!found;q++){ uint64_t need=(tk+mk-B[q])%mk; if(has(A,la,need)) found=1; }
        if(found){kbest=k;break;}
      }
      if(kbest==M) npass++; else nfail++;
      printf("g=%d w=%d c=%ld t0=%d (block %d, r=%d): %s%d\n",g,w,c,t0,t0/p,t0%p,kbest==M?"PASS k=":"FAIL best k=",kbest);
    }
    if(ncfg==1) break;
  }
  fprintf(stderr,"g=%d w=%d: %ld PASS, %ld FAIL\n",g,w,npass,nfail);
  (void)Ar; return 0;
}
