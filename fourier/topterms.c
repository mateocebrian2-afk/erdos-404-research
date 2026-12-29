/* topterms.c: S_k(1,p) by levels (as percond.c, double precision) and the largest single terms
   prod_v beta_v(w), with each level's beta_v(w)/m_v and centred residue w*u_v mod p^(k-v). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#define K 40
int main(int argc,char**argv){
  int p=atoi(argv[1]), k=atoi(argv[2]);
  uint64_t pw[20]; pw[0]=1; for(int i=1;i<=k;i++) pw[i]=pw[i-1]*p;
  uint64_t pk=pw[k], cs[4096]; int lev[4096], cnt=0, val=0; uint64_t u=1;
  for(long n=2;;n++){ long m=n; int e=0; while(m%p==0){m/=p;e++;} val+=e; if(val>=k) break;
    u=(u*(uint64_t)(m%(long)pk))%pk; cs[cnt]=u; lev[cnt]=val; cnt++; }
  double *prev=NULL, mv[64]; double S=0; double topv[K]; uint64_t topw[K]; int nt=0;
  for(int j=1;j<=k;j++){
    int v=k-j; uint64_t q=pw[j], qp=pw[j-1], c[64], a[64]; int nc=0;
    for(int i=0;i<cnt;i++) if(lev[i]==v) c[nc++]=cs[i]%q;
    double *cur=(j<k)? malloc(sizeof(double)*q):NULL, M=0, mb=0, sc=M_PI/(double)q, units=(double)(q-qp);
    for(int i=0;i<nc;i++) a[i]=0;
    for(uint64_t w=0;w<q;w++){
      if(w%p){ double b=1; for(int i=0;i<nc;i++) b*=fabs(cos(sc*(double)a[i]));
        double t=((j==1)?1.0:prev[w%qp])*b; M+=t; mb+=b; if(cur) cur[w]=t;
        if(j==k){ if(nt<K){topv[nt]=t;topw[nt]=w;nt++;} else { int mi=0; for(int i=1;i<K;i++) if(topv[i]<topv[mi]) mi=i;
                  if(t>topv[mi]){topv[mi]=t;topw[mi]=w;} } } }
      for(int i=0;i<nc;i++){ a[i]+=c[i]; if(a[i]>=q) a[i]-=q; }
    }
    mv[v]=mb/units; if(prev) free(prev); prev=cur; if(j==k) S=M;
  }
  /* sort top terms */
  for(int i=0;i<nt;i++) for(int l=i+1;l<nt;l++) if(topv[l]>topv[i]){double x=topv[i];topv[i]=topv[l];topv[l]=x; uint64_t y=topw[i];topw[i]=topw[l];topw[l]=y;}
  double acc=0; printf("p=%d k=%d S_k=%.6e\n",p,k,S);
  for(int i=0;i<nt;i++){ acc+=topv[i]; uint64_t w=topw[i];
    printf("#%2d w=%llu term/S=%.4f cum=%.4f |",i+1,(unsigned long long)w,topv[i]/S,acc/S);
    for(int v=k-1;v>=0;v--){ uint64_t q=pw[k-v]; double b=1; long long cu=-1;
      for(int t=0;t<cnt;t++) if(lev[t]==v){ uint64_t aa=(w%q)*(cs[t]%q)%q; b*=fabs(cos(M_PI*(double)aa/(double)q)); if(cu<0){cu=(long long)aa; if(cu>(long long)q/2) cu-=q;} }
      printf(" v%d:%.2f(%lld)",v,b/mv[v],cu); }
    printf("\n"); }
  return 0;
}
