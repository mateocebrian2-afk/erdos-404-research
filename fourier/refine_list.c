/* Chunked: for children c = p*i mod p^j, i in [i0,i1): R_{j+1}(c) (t mod p^j) and exact m_j(c)/(2/pi)^p (units mod p^j).
   Same mathematics as refine.c; interleaved float table {G, |cos|} (values rounded to float: relative error < 6e-8 per factor),
   double accumulation.  Output lines: n0 R_{j+1} m_j/ref.  Usage: refine2 p j i0 i1 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef struct { float g, c; } gc;
int main(int argc,char**argv){
  int p=atoi(argv[1]), j=atoi(argv[2]); FILE*fl=fopen(argv[3],"r"); uint64_t*L=malloc(8*100000); long nl=0; unsigned long long tmp; while(fscanf(fl,"%llu",&tmp)==1) L[nl++]=tmp; fclose(fl); long i0=0,i1=nl;
  uint64_t q=1; for(int e=0;e<j;e++) q*=p;
  gc*tb=malloc(q*sizeof(gc));
  for(uint64_t x=0;x<q;x++){ tb[x].g=(float)(2.0-(M_PI/2)*fabs(sin(M_PI*(double)x/(double)q))); tb[x].c=(float)fabs(cos(M_PI*(double)x/(double)q)); }
  double ref=pow(2/M_PI,p), units=(double)(q-q/p); long n=i1-i0;
  double*Ro=malloc(n*8), *Mo=malloc(n*8);
  #pragma omp parallel for schedule(dynamic,1)
  for(long k=0;k<n;k++){
    uint64_t n0=L[k], P[64], x[64]; P[0]=1;
    for(int r=1;r<p;r++) P[r]=(uint64_t)(((unsigned __int128)P[r-1]*((n0+r)%q))%q);
    for(int r=0;r<p;r++) x[r]=0;
    double SG=pow(2.0,p), SC=0; uint64_t half=(q-1)/2; unsigned tm=0;
    for(uint64_t t=1;t<=half;t++){
      if(++tm==(unsigned)p) tm=0;
      double pg=1, pc=1;
      for(int r=0;r<p;r++){ uint64_t v=x[r]+P[r]; v-= (v>=q)?q:0; x[r]=v; gc e=tb[v]; pg*=e.g; pc*=e.c; }
      SG+=2*pg; if(tm) SC+=2*pc;
    }
    Ro[k]=SG/(double)q; Mo[k]=SC/units/ref;
  }
  for(long k=0;k<n;k++) printf("%llu %.9f %.9f\n",(unsigned long long)L[k],Ro[k],Mo[k]);
  return 0;
}
