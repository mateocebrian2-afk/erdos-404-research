/* sis.c: sequential importance sampling of the window sums W_{k,j} of S_k(1,p), j = 1..J, at depths
   far beyond exhaustive computation (J <= 24).
   W_{k,j} = sum over units x mod p^j of prod over the levels of precision i <= j of B_i(x mod p^i), where
   B_i is the product of M(theta) = (1+cos^2(pi theta))/2 (mode 0, majorant) or |cos(pi theta)| (mode 1)
   over the factorials of the level with valuation k-i, theta = x * u(n!) / p^i.
   A path chooses the digits d_0 (nonzero), d_1, ... of x one at a time; at depth i the next digit is drawn
   with probability proportional to B_i(child), and the weight is multiplied by the fibre sum
   F_i = sum over the p (or p-1) children of B_i. The product F_1...F_j is an unbiased estimate of W_{k,j}.
   Unit parts u(n!) are computed exactly mod p^J with 128-bit arithmetic; phases are accumulated digit by
   digit from exact fractions frac(u/p^m), so no precision is lost at large J.
   Usage: sisfrom p k J npaths seed mode n0   (p <= 31, p^J < 2^90: J <= 24 for p = 13, J <= 18 for p = 29)
   sisfrom.c: as sis.c, but starts the factorial loop at n0 (below the window) with unit part 1 and v_p((n0-1)!) from
   Legendre's formula. Window sums are invariant under a common unit factor, so the results equal those of sis.c.       Output: estimate and standard error of W_{k,j} for j = 1..J. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned __int128 u128;
static u128 mulmod(u128 a, u128 b, u128 m){ /* a,b < m < 2^90 */
  u128 r=0; for(int s=2;s>=0;s--){ uint64_t ch=(uint64_t)((b>>(32*s))&0xffffffffULL); r=((r<<32)+a*ch)%m; } return r; }
static uint64_t rs=0x9E3779B97F4A7C15ULL; static double urand(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)*(1.0/9007199254740992.0); }
int main(int argc,char**argv){
  int p=atoi(argv[1]); long k=atol(argv[2]); int J=atoi(argv[3]); long np=atol(argv[4]); rs+=atol(argv[5])*0x2545F4914F6CDD1DULL; int mode=atoi(argv[6]); long n0=atol(argv[7]);
  if(J>k) J=(int)k; if(J>24){ fprintf(stderr,"J<=24\n"); return 1; }
  u128 pw[26]; pw[0]=1; for(int i=1;i<=J;i++) pw[i]=pw[i-1]*(u128)p;
  if(pw[J] >= ((u128)1<<90)){ fprintf(stderr,"p^J must be below 2^90 (mulmod)\n"); return 1; }
  u128 Q=pw[J], u=1; long val=0; { long q=p; while(q<=n0-1){ val+=(n0-1)/q; if(q>(n0-1)/p) break; q*=p; } }
  static double Fr[25][32][25];   /* Fr[i][r][m] = frac(u_r / p^m) for the factorials of the level of precision i */
  int nf[25]; for(int i=0;i<=J;i++) nf[i]=0;
  if(val>=k-J){ fprintf(stderr,"n0 too large\n"); return 1; }
  for(long n=n0;;n++){ long m=n; int e=0; while(m%p==0){m/=p;e++;} val+=e; if(val>=k) break;
    u=mulmod(u,(u128)m%Q,Q);
    if(val>=k-J){ int i=(int)(k-val); int r=nf[i]++; for(int mm=1;mm<=i;mm++){ u128 rr=u%pw[mm]; Fr[i][r][mm]=(double)rr/(double)pw[mm]; } } }
  double S[25]={0}, S2[25]={0};
  int dig[25];
  for(long t=0;t<np;t++){
    double logw=0;
    for(int i=1;i<=J;i++){
      double base[32]; int nc=nf[i];
      for(int r=0;r<nc;r++){ double s=0; for(int a=0;a<i-1;a++) s+=dig[a]*Fr[i][r][i-a]; base[r]=s; }
      double B[32], F=0; int d0=(i==1)?1:0;
      for(int d=d0; d<p; d++){ double b=1;
        for(int r=0;r<nc;r++){ double th=base[r]+d*Fr[i][r][1]; double c=cos(M_PI*th); b*= (mode==0)? 0.5+0.5*c*c : fabs(c); }
        B[d]=b; F+=b; }
      double x=urand()*F, acc=0; int pick=p-1;
      for(int d=d0; d<p; d++){ acc+=B[d]; if(x<acc){ pick=d; break; } }
      dig[i-1]=pick; logw+=log(F);
      double w=exp(logw); S[i]+=w; S2[i]+=w*w;
    }
  }
  printf("# p=%d k=%ld J=%d paths=%ld mode=%s\n",p,k,J,np,mode==0?"M":"cos");
  for(int i=1;i<=J;i++){ double m=S[i]/np, v=S2[i]/np-m*m; if(v<0)v=0;
    printf("k=%ld j=%d nfac=%d W=%.5e se=%.2e rel=%.4f\n",k,i,nf[i],m,sqrt(v/np),m>0?sqrt(v/np)/m:0); }
  return 0;
}
