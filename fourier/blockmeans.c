/* Block means m_j(n0) = mean over units y mod q=p^j of prod_{r=0}^{p-1} |cos(pi y P_r/q)|, P_r = prod_{s=1}^r (n0+s).
   m_j depends only on n0 mod q (n0 = 0 mod p).  Modes:
     ex p j          : all classes n0 = p*i mod q; print max, argmax, min, ratios to (2/pi)^p
     one p j n0      : single block start n0 (any integer, reduced mod q)
     lev0 p j a      : the partial first block, elements n=a+1..p-1, phases y*n!/q */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static double *ct; static uint64_t q;
static double mean_for(const uint64_t*P,int np,int p){
  double s=0; long nu=0;
  #pragma omp parallel for reduction(+:s,nu) schedule(static)
  for(uint64_t y=1;y<q;y++){ if(y%p==0) continue; double pr=1;
    for(int r=0;r<np;r++){ pr*=ct[(uint64_t)(((unsigned __int128)y*P[r])%q)]; } s+=pr; nu++; }
  return s/nu;
}
int main(int argc,char**argv){
  const char*mode=argv[1]; int p=atoi(argv[2]); int j=atoi(argv[3]);
  q=1; for(int i=0;i<j;i++) q*=p;
  ct=malloc(q*sizeof(double)); for(uint64_t x=0;x<q;x++) ct[x]=fabs(cos(M_PI*(double)x/(double)q));
  double ref=pow(2/M_PI,p); uint64_t P[64];
  if(!strcmp(mode,"ex")){
    double mx=-1,mn=1e9; uint64_t amx=0,amn=0;
    for(uint64_t i=0;i<q/p;i++){ uint64_t n0=(uint64_t)p*i; P[0]=1%q;
      for(int r=1;r<p;r++) P[r]=(uint64_t)(((unsigned __int128)P[r-1]*((n0+r)%q))%q);
      double m=mean_for(P,p,p); if(m>mx){mx=m;amx=n0;} if(m<mn){mn=m;amn=n0;} }
    printf("p=%d j=%d classes=%llu  max m=%.6g (=%.4f x (2/pi)^p) at n0=%llu (v_p=%d)   min m=%.6g (=%.4f x) at n0=%llu\n",
      p,j,(unsigned long long)(q/p),mx,mx/ref,(unsigned long long)amx,
      ({int e=0; uint64_t t=amx; if(t==0) e=j; else while(t%p==0){t/=p;e++;} e;}),mn,mn/ref,(unsigned long long)amn);
  } else if(!strcmp(mode,"one")){
    uint64_t n0=strtoull(argv[4],0,10)%q; P[0]=1%q;
    for(int r=1;r<p;r++) P[r]=(uint64_t)(((unsigned __int128)P[r-1]*((n0+r)%q))%q);
    double m=mean_for(P,p,p); printf("p=%d j=%d n0=%s  m=%.6g (=%.4f x (2/pi)^p)\n",p,j,argv[4],m,m/ref);
  } else { int a=atoi(argv[4]); int np=0; uint64_t f=1;
    for(int n=1;n<p;n++){ f=(uint64_t)(((unsigned __int128)f*n)%q); if(n>a) P[np++]=f; }
    double m=mean_for(P,np,p); printf("p=%d j=%d level-0 block n=%d..%d (%d elements)  m=%.6g\n",p,j,a+1,p-1,np,m);
  }
  return 0;
}
