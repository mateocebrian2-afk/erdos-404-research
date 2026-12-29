/* window.c: coarse window sums W_{k,J} of S_k(1,p), for |cos| and for the majorant M = (1+cos^2)/2.
   The window of depth J consists of the levels of S_k with precision <= J, i.e. valuations k-J..k-1
   (blocks starting near n ~ (p-1)k, "far out" when k is large). Only unit parts mod p^Jmax are needed,
   so k can be large. For j = 1..Jmax this prints, for both weights:
     W_j = sum over units w mod p^j of the product of the levels of precision <= j  (= W_{k,j}),
     m_j = block mean of level j (over units mod p^j), c_j = W_j/(p m_j W_{j-1}) (c_1 = 1),
     A_j = prod c_j = W_j / (independent model phi(p) m_1 prod_{i=2..j} p m_i).
   Gates (missing levels) have m = 1 and c = 1 exactly.
   Usage: window p k Jmax */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
int main(int argc,char**argv){
  int p=atoi(argv[1]); long k=atol(argv[2]); int Jm=atoi(argv[3]);
  if(Jm>k) Jm=(int)k;
  uint64_t pw[20]; pw[0]=1; for(int i=1;i<=Jm;i++) pw[i]=pw[i-1]*p;
  uint64_t Q=pw[Jm];
  static uint64_t cs[100000]; static int lev[100000]; int cnt=0; long val=0; uint64_t u=1; long nfirst=-1;
  for(long n=2;;n++){ long m=n; int e=0; while(m%p==0){m/=p;e++;} val+=e; if(val>=k) break;
    u=(u*(uint64_t)(m%(long)Q))%Q;
    if(val>=k-Jm){ if(nfirst<0) nfirst=n; cs[cnt]=u; lev[cnt]=(int)val; cnt++; } }
  printf("# p=%d k=%ld Jmax=%d window starts at n=%ld (%d factorials)\n",p,k,Jm,nfirst,cnt);
  float *prevA=NULL,*prevM=NULL; double WA=0,WM=0,AA=1,AM=1;
  for(int j=1;j<=Jm;j++){
    long v=k-j; uint64_t q=pw[j], qp=pw[j-1], c[64], a[64]; int nc=0;
    for(int i=0;i<cnt;i++) if(lev[i]==v) c[nc++]=cs[i]%q;
    int keep=(j<Jm);
    float *curA=keep? malloc(sizeof(float)*q):NULL, *curM=keep? malloc(sizeof(float)*q):NULL;
    double sA=0,sM=0,mA=0,mM=0, sc=M_PI/(double)q, units=(double)(q-qp);
    for(int i=0;i<nc;i++) a[i]=0;
    for(uint64_t w=0;w<q;w++){
      if(w%p){ double bA=1,bM=1; for(int i=0;i<nc;i++){ double cc=cos(sc*(double)a[i]); bA*=fabs(cc); bM*=0.5+0.5*cc*cc; }
        double pA=(j==1)?1.0:prevA[w%qp], pM=(j==1)?1.0:prevM[w%qp];
        sA+=pA*bA; sM+=pM*bM; mA+=bA; mM+=bM; if(keep){ curA[w]=(float)(pA*bA); curM[w]=(float)(pM*bM); } }
      for(int i=0;i<nc;i++){ a[i]+=c[i]; if(a[i]>=q) a[i]-=q; }
    }
    mA/=units; mM/=units;
    double cA=(j==1)? 1.0 : sA/((double)p*mA*WA), cM=(j==1)? 1.0 : sM/((double)p*mM*WM);
    AA*=cA; AM*=cM; WA=sA; WM=sM;
    printf("k=%ld j=%d v=%ld nfac=%d | cos: W=%.4e m/(2/pi)^n=%.4f c=%.4f A=%.4f | M: W=%.4e m/(3/4)^n=%.4f c=%.4f A=%.4f\n",
      k,j,v,nc,WA,mA/pow(2.0/M_PI,nc),cA,AA,WM,mM/pow(0.75,nc),cM,AM);
    fflush(stdout);
    if(prevA){free(prevA);free(prevM);} prevA=curA; prevM=curM;
  }
  return 0;
}
