#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128;
int main(int argc,char**argv){ int p=13,g=7,w=3; long c=atol(argv[1]); int M=w-1+g; uint64_t N=1; for(int i=0;i<M;i++) N*=p;
 uint64_t pg1=1; for(int i=0;i<g-1;i++) pg1*=p;
 u128 j0=((u128)pg1*(uint64_t)c + (u128)N*4 - (uint64_t)w) % N; u128 Wfac=1, pi=1;
 for(int i=0;i<w;i++){ u128 j=(j0+i)%N; u128 P=1;
  for(int r=0;r<p;r++){ if(r>0) P=(P*((j*p+r)%N))%N; printf("%llu\n",(unsigned long long)((((pi*Wfac)%N)*P)%N)); }
  Wfac=(Wfac*P)%N; Wfac=(Wfac*((j+1)%N))%N; pi=(pi*p)%N; } }
