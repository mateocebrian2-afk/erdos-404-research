/* avgwin.c: exact average of gate-free majorant window sums over a complete residue system of window positions.
   A gate-free window of depth J consists of the J consecutive blocks with indices m, m+1, ..., m+J-1
   (block m+i starts at n0 = p(m+i); level i has precision J-i), with p not dividing m+1, ..., m+J-1.
   After absorbing the unit part of (pm)!, its multipliers are the integer polynomials
     c_{i,r}(m) = prod_{i'<i} [ P_{p-1}(p(m+i')) (m+i'+1) ] * P_r(p(m+i)),   P_r(X) = (X+1)...(X+r),
   and W(m) = sum over units x mod p^J of prod_{i,r} M(x c_{i,r}(m) / p^{J-i}), M = (1+cos^2)/2.
   W(m) depends only on m mod p^J. This program computes W(m) for every gate-free residue m mod p^J,
   and prints the average, the minimum and maximum, and the generic independent model
     model = W_1 * (p (3/4)^p)^{J-1},  W_1 = sum over units x mod p of prod_r M(x r!/p).
   Usage: avgwin p J */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
int main(int argc,char**argv){
  int p=atoi(argv[1]), J=atoi(argv[2]);
  uint64_t pw[16]; pw[0]=1; for(int i=1;i<=J;i++) pw[i]=pw[i-1]*p;
  uint64_t Q=pw[J];
  /* W_1 */
  double W1=0; { uint64_t f=1; uint64_t fr[64]; for(int r=0;r<p;r++){ if(r>0) f=(f*r)%p; fr[r]=f; }
    for(int x=1;x<p;x++){ double b=1; for(int r=0;r<p;r++){ double c=cos(M_PI*(double)((x*fr[r])%p)/p); b*=0.5+0.5*c*c; } W1+=b; } }
  double model=W1*pow(p*pow(0.75,p),J-1);
  double sum=0, mn=1e300, mx=0; long cnt=0;
  static uint64_t c[16][64];
  for(uint64_t m=0;m<Q;m++){
    int ok=1; for(int i=1;i<J;i++) if((m+i)%p==0) ok=0;
    if(!ok) continue;
    /* multipliers mod p^J */
    uint64_t U=1;
    for(int i=0;i<J;i++){
      uint64_t n0=(uint64_t)p*((m+i)%Q)%Q, P=1;
      for(int r=0;r<p;r++){ if(r>0) P=(unsigned __int128)P*((n0+r)%Q)%Q; c[i][r]=(unsigned __int128)U*P%Q; }
      /* U_{i+1} = U_i * P_{p-1}(n0) * (m+i+1) */
      U=(unsigned __int128)U*P%Q; U=(unsigned __int128)U*((m+i+1)%Q)%Q;
    }
    double W=0;
    for(uint64_t x=1;x<Q;x++){ if(x%p==0) continue; double f=1;
      for(int i=0;i<J && f>0;i++){ uint64_t q=pw[J-i]; for(int r=0;r<p;r++){ uint64_t a=(unsigned __int128)(x%q)*(c[i][r]%q)%q; double cc=cos(M_PI*(double)a/(double)q); f*=0.5+0.5*cc*cc; } }
      W+=f; }
    double rr=W/model; sum+=W; cnt++; if(rr<mn) mn=rr; if(rr>mx) mx=rr;
  }
  printf("p=%d J=%d gate-free residues=%ld  W1=%.6e model=%.6e  average W=%.6e  average/model=%.5f  min/model=%.4f max/model=%.4f\n",
    p,J,cnt,W1,model,sum/cnt,sum/cnt/model,mn,mx);
  return 0;
}
