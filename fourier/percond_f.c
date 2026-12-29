/* percond.c: exact per-level conditional decoupling constants for S_k(1,p).
   Levels ordered by precision j = k - v. Phi_j(w) = product of the block products
   beta_v over levels of precision <= j, a function of w mod p^j; M_j = sum of Phi_j over units.
   c_1 = M_1/(phi(p) m_1), c_j = M_j/(p m_j M_{j-1}); prod_j c_j = S_k/(phi(p^k) prod_v m(v)).
   Gates (no factorial at level v) have beta = 1 and c_j = 1 exactly. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
int main(int argc,char**argv){
  int p=atoi(argv[1]), k=atoi(argv[2]);
  uint64_t pw[20]; pw[0]=1; for(int i=1;i<=k;i++) pw[i]=pw[i-1]*p;
  uint64_t pk=pw[k], cs[4096]; int lev[4096], cnt=0, val=0; uint64_t u=1;
  for(long n=2;;n++){ long m=n; int e=0; while(m%p==0){m/=p;e++;} val+=e; if(val>=k) break;
    u=(u*(uint64_t)(m%(long)pk))%pk; cs[cnt]=u; lev[cnt]=val; cnt++; }
  float *prev=NULL; double Mprev=0, prod=1, ref=2.0/M_PI;
  for(int j=1;j<=k;j++){
    int v=k-j; uint64_t q=pw[j], qp=pw[j-1], c[64], a[64]; int nc=0;
    for(int i=0;i<cnt;i++) if(lev[i]==v) c[nc++]=cs[i]%q;
    float *cur=(j<k)? malloc(sizeof(float)*q):NULL; double M=0, mb=0, sc=M_PI/(double)q, units=(double)(q-qp);
    for(int i=0;i<nc;i++) a[i]=0;
    for(uint64_t w=0;w<q;w++){
      if(w%p){ double b=1; for(int i=0;i<nc;i++) b*=fabs(cos(sc*(double)a[i]));
        double pr=(j==1)?1.0:prev[w%qp]; M+=pr*b; mb+=b; if(cur) cur[w]=(float)(pr*b); }
      for(int i=0;i<nc;i++){ a[i]+=c[i]; if(a[i]>=q) a[i]-=q; }
    }
    double m=mb/units, cj=(j==1)? M/(units*m) : M/((double)p*m*Mprev); prod*=cj;
    printf("p=%d k=%d j=%d v=%d nfac=%d gate=%d m/(2/pi)^nfac=%.4f c_j=%.4f cumprod=%.4f\n",
           p,k,j,v,nc,nc==0,m/pow(ref,nc),cj,prod);
    if(prev) free(prev); prev=cur; Mprev=M;
  }
  printf("p=%d k=%d S_k=%.6e S_k/model=%.4f\n",p,k,Mprev,prod); return 0;
}
