/* pc_last2.c: S_k(1,p) and per-level constants, with levels of precision <= k-2 stored (float)
   and the two finest levels (precisions k-1 and k) evaluated on the fly.
   Usage: pc_last2 p k part nparts   -> prints M_j, m_j for j <= k-2 and partial sums for j = k-1, k
   over the share [part/nparts] of prefixes x mod p^(k-2). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
int main(int argc,char**argv){
  int p=atoi(argv[1]), k=atoi(argv[2]), part=atoi(argv[3]), np=atoi(argv[4]);
  uint64_t pw[24]; pw[0]=1; for(int i=1;i<=k;i++) pw[i]=pw[i-1]*p;
  uint64_t pk=pw[k], cs[4096], u=1; int lev[4096], cnt=0, val=0;
  for(long n=2;;n++){ long m=n; int e=0; while(m%p==0){m/=p;e++;} val+=e; if(val>=k) break;
    u=(u*(uint64_t)(m%(long)pk))%pk; cs[cnt]=u; lev[cnt]=val; cnt++; }
  float *prev=NULL; double Mprev=0;
  for(int j=1;j<=k-2;j++){
    int v=k-j; uint64_t q=pw[j], qp=pw[j-1], c[64], a[64]; int nc=0;
    for(int i=0;i<cnt;i++) if(lev[i]==v) c[nc++]=cs[i]%q;
    float *cur=malloc(sizeof(float)*q); double M=0, mb=0, sc=M_PI/(double)q, units=(double)(q-qp);
    for(int i=0;i<nc;i++) a[i]=0;
    for(uint64_t w=0;w<q;w++){
      if(w%p){ double b=1; for(int i=0;i<nc;i++) b*=fabs(cos(sc*(double)a[i]));
        double t=((j==1)?1.0:(double)prev[w%qp])*b; M+=t; mb+=b; cur[w]=(float)t; } else cur[w]=0;
      for(int i=0;i<nc;i++){ a[i]+=c[i]; if(a[i]>=q) a[i]-=q; }
    }
    if(part==0) printf("j=%d v=%d nfac=%d M=%.10e m=%.10e\n",j,v,nc,M,mb/units);
    if(prev) free(prev); prev=cur; Mprev=M;
  }
  /* last two levels: v=1 at precision k-1, v=0 at precision k */
  uint64_t q2=pw[k-2], q1=pw[k-1], q0=pk, c1[64], c0[64]; int n1=0, n0c=0;
  for(int i=0;i<cnt;i++){ if(lev[i]==1) c1[n1++]=cs[i]%q1; if(lev[i]==0) c0[n0c++]=cs[i]%q0; }
  uint64_t step0[64]; for(int i=0;i<n0c;i++) step0[i]=(q1%q0)*(c0[i]%q0)%q0;
  double s1=M_PI/(double)q1, s0=M_PI/(double)q0, M1=0, M0=0, mb1=0, mb0=0;
  uint64_t xlo=q2*part/np, xhi=q2*(part+1)/np;
  for(uint64_t x=xlo;x<xhi;x++){ if(x%p==0) continue; double fx=prev[x];
    for(int d1=0; d1<p; d1++){ uint64_t y=x+d1*q2; double b1=1;
      for(int i=0;i<n1;i++){ uint64_t aa=(y*c1[i])%q1; b1*=fabs(cos(s1*(double)aa)); }
      mb1+=b1; double t1=fx*b1; M1+=t1;
      uint64_t a0[64]; for(int i=0;i<n0c;i++) a0[i]=(y*c0[i])%q0;
      double inner=0;
      for(int d0=0; d0<p; d0++){ double b0=1; for(int i=0;i<n0c;i++){ b0*=fabs(cos(s0*(double)a0[i])); a0[i]+=step0[i]; if(a0[i]>=q0) a0[i]-=q0; }
        mb0+=b0; inner+=b0; }
      M0+=t1*inner;
    }
  }
  printf("part=%d/%d M_%d=%.10e M_%d=%.10e sumb_%d=%.10e sumb_%d=%.10e\n",part,np,k-1,M1,k,M0,k-1,mb1,k,mb0);
  return 0;
}
