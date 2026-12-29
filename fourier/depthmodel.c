/* Depth-independence test for S_k(a,p) = sum_{w unit mod p^k} prod_{n>a, v(n!)<k} |cos(pi w n!/p^k)|.
   Level v block: elements n with v_p(n!) = v; their phases depend on w mod p^(k-v) only.
   m(v) = mean over units y mod p^(k-v) of the block product.  Model I_k = phi(p^k) * prod_v m(v).
   Also adjacent-level ratios E[b_v b_v'] / (m(v) m(v')) for consecutive present levels v < v'.
   Usage: depthmodel p a k */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned __int128 u128;
int main(int argc,char**argv){
  int p=atoi(argv[1]); long a=atol(argv[2]); int k=atoi(argv[3]);
  uint64_t M=1; for(int i=0;i<k;i++) M*=p;
  /* elements */
  int cap=4096, cnt=0; int *lv=malloc(cap*sizeof(int)); uint64_t *uf=malloc(cap*8), *ff=malloc(cap*8);
  uint64_t u=1, f=1; int v=0;
  for(long n=1;;n++){
    long m=n; int e=0; while(m%p==0){m/=p;e++;}
    u=(uint64_t)(((u128)u*(uint64_t)(m%M))%M); v+=e; f=(uint64_t)(((u128)f*(uint64_t)(n%M))%M);
    if(v>=k) break;
    if(n>a){ lv[cnt]=v; uf[cnt]=u; ff[cnt]=f; cnt++; }
  }
  /* exact S_k */
  double S=0;
  #pragma omp parallel for reduction(+:S) schedule(dynamic,4096)
  for(uint64_t w=1;w<M;w++){ if(w%p==0) continue; double pr=1;
    for(int i=0;i<cnt;i++){ uint64_t x=(uint64_t)(((u128)w*ff[i])%M); pr*=fabs(cos(M_PI*(double)x/(double)M)); }
    S+=pr; }
  /* block means */
  double logI=log((double)(M-M/p)); int present[64]={0}; double mv[64];
  for(int L=0;L<k;L++){ int any=0; for(int i=0;i<cnt;i++) if(lv[i]==L) any=1; present[L]=any; if(!any){ mv[L]=1; continue; }
    uint64_t q=1; for(int i=0;i<k-L;i++) q*=p; double s=0; long nu=0;
    #pragma omp parallel for reduction(+:s,nu)
    for(uint64_t y=1;y<q;y++){ if(y%p==0) continue; double pr=1;
      for(int i=0;i<cnt;i++) if(lv[i]==L){ uint64_t x=(uint64_t)(((u128)y*(uf[i]%q))%q); pr*=fabs(cos(M_PI*(double)x/(double)q)); }
      s+=pr; nu++; }
    mv[L]=s/nu; logI+=log(mv[L]); }
  double I=exp(logI);
  printf("p=%d a=%ld k=%d elements=%d S_exact=%.6g I_model=%.6g R=S/I=%.4f missing_levels=",p,a,k,cnt,S,I,S/I);
  for(int L=0;L<k;L++) if(!present[L]) printf("%d,",L); printf("\n");
  /* adjacent present-level pair ratios */
  double rmin=1e300,rmax=0; int Lmin=-1,Lmax=-1;
  for(int L=0;L<k;L++){ if(!present[L]) continue; int L2=L+1; while(L2<k && !present[L2]) L2++; if(L2>=k) break;
    uint64_t q1=1; for(int i=0;i<k-L;i++) q1*=p; uint64_t q2=1; for(int i=0;i<k-L2;i++) q2*=p;
    double s=0; long nu=0;
    #pragma omp parallel for reduction(+:s,nu)
    for(uint64_t y=1;y<q1;y++){ if(y%p==0) continue; double pr=1;
      for(int i=0;i<cnt;i++){ if(lv[i]==L){ uint64_t x=(uint64_t)(((u128)y*(uf[i]%q1))%q1); pr*=fabs(cos(M_PI*(double)x/(double)q1)); }
                              else if(lv[i]==L2){ uint64_t y2=y%q2; uint64_t x=(uint64_t)(((u128)y2*(uf[i]%q2))%q2); pr*=fabs(cos(M_PI*(double)x/(double)q2)); } }
      s+=pr; nu++; }
    double r=(s/nu)/(mv[L]*mv[L2]); if(r<rmin){rmin=r;Lmin=L;} if(r>rmax){rmax=r;Lmax=L;}
    printf("  pair levels %d,%d (precisions p^%d,p^%d): ratio %.4f%s\n",L,L2,k-L,k-L2,r,(L2>L+1)?"  [across a gate]":"");
  }
  printf("  pair ratio range %.4f (levels from %d) .. %.4f (levels from %d)\n",rmin,Lmin,rmax,Lmax);
  return 0;
}
