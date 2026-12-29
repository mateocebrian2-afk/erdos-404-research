/* nestsup.c: worst case over prefixes of nested fibre sums, levels taken together.
   F_0(x) = sum_d beta_0(x + d p^(k-1))                      (x mod p^(k-1))
   F_s(x) = sum_d beta_s(x + d p^(k-s-1)) F_{s-1}(x + d p^(k-s-1))   (x mod p^(k-s-1)), beta = 1 at a gate.
   Reports sup over unit prefixes of F_s, F_s at the prefix of w=1 (aligned for level 0), and the
   single-level worst fibre sum of level s at its precision, for comparison. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t cs[4096]; static int lev[4096], cnt=0;
static double beta(int v, uint64_t w, uint64_t q){ double b=1; for(int i=0;i<cnt;i++) if(lev[i]==v){ uint64_t a=(w%q)*(cs[i]%q)%q; b*=fabs(cos(M_PI*(double)a/(double)q)); } return b; }
int main(int argc,char**argv){
  int p=atoi(argv[1]), k=atoi(argv[2]), G=atoi(argv[3]);
  uint64_t pw[24]; pw[0]=1; for(int i=1;i<=k;i++) pw[i]=pw[i-1]*p;
  uint64_t pk=pw[k], u=1; int val=0;
  for(long n=2;;n++){ long m=n; int e=0; while(m%p==0){m/=p;e++;} val+=e; if(val>=k) break; u=(u*(uint64_t)(m%(long)pk))%pk; cs[cnt]=u; lev[cnt]=val; cnt++; }
  /* stage 0 and 1 together, F_1 stored */
  uint64_t q1=pw[k-2], q0=pw[k-1];
  float *F=malloc(sizeof(float)*q1); double sup0=0, sup1=0, psi1=0;
  for(uint64_t x=0;x<q1;x++){
    double f1=0, ps=0;
    for(int d=0;d<p;d++){ uint64_t y=x+d*q1; double b1=beta(1,y,pw[k-1]); double f0=0;
      for(int e=0;e<p;e++) f0+=beta(0,y+e*q0,pk);
      if(y%p && f0>sup0) sup0=f0; f1+=b1*f0; ps+=b1; }
    F[x]=(float)f1; if(x%p){ if(f1>sup1) sup1=f1; if(ps>psi1) psi1=ps; }
  }
  /* aligned prefix value: w=1 */
  double f0a=0; for(int e=0;e<p;e++) f0a+=beta(0,1+e*q0,pk);
  printf("p=%d k=%d  level 0 (prec %d): sup F=%.5f  at w=1: %.5f\n",p,k,k,sup0,f0a);
  printf("p=%d k=%d  levels 0..1 (prec %d..%d): sup F=%.5f  at w=1: %.5f   single-level sup of level 1: %.5f\n",p,k,k-1,k,sup1,(double)F[1%q1],psi1);
  for(int s=2;s<G;s++){
    uint64_t qs=pw[k-s-1], qn=pw[k-s]; float *Fn=malloc(sizeof(float)*qs); double sup=0, psi=0;
    int gate=1; for(int i=0;i<cnt;i++) if(lev[i]==s) gate=0;
    for(uint64_t x=0;x<qs;x++){ double f=0, ps=0;
      for(int d=0;d<p;d++){ uint64_t y=x+d*qs; double b=gate?1.0:beta(s,y,qn); f+=b*F[y]; ps+=b; }
      Fn[x]=(float)f; if(x%p){ if(f>sup) sup=f; if(ps>psi) psi=ps; } }
    printf("p=%d k=%d  levels 0..%d (prec %d..%d)%s: sup F=%.5f  at w=1: %.5f   single-level sup of level %d: %.5f\n",
           p,k,s,k-s,k,gate?" [gate]":"",sup,(double)Fn[1%qs],s,psi);
    free(F); F=Fn; if(qs<=(uint64_t)p) break;
  }
  return 0;
}
