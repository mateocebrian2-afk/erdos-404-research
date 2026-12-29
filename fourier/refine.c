/* Branch-and-bound refinement of block-mean bounds (DEPTH.md §5 method).
   R_j(n0) = p^-(j-1) sum_{t mod p^(j-1)} prod_r G(t P_r / p^(j-1)),  G(x)=2-(pi/2)|sin pi x|,  P_r = prod_{s<=r}(n0+s).
   m_j(n0)/(2/pi)^p <= R_j(n0),  R_{j+1}(n0) <= R_j(n0 mod p^(j-1)).
   Mode "all p j":   R_j for every class n0 = p*i mod p^(j-1); writes "n0 R" lines.
   Mode "kids p j T file": for every class in file (mod p^(j-1)) with R > T, every child n0' mod p^j:
        R_{j+1}(n0') (sum over t mod p^j) and exact m_j(n0')/(2/pi)^p (units y mod p^j), in one pass.
   Incremental t*P_r mod q by additions; symmetry t <-> q-t (G and |cos| are even). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint64_t ipow(int p,int e){ uint64_t q=1; while(e--) q*=p; return q; }
static void prods(int p,uint64_t n0,uint64_t q,uint64_t*P){ P[0]=1%q; for(int r=1;r<p;r++) P[r]=(uint64_t)(((unsigned __int128)P[r-1]*((n0+r)%q))%q); }
/* returns sum over t=0..q-1 of prod G (in *sg) and sum over units of prod |cos| (in *sc) */
static void pass(int p,uint64_t q,const uint64_t*P,const double*gt,const double*ct,double*sg,double*sc,int want_c){
  uint64_t x[64]; for(int r=0;r<p;r++) x[r]=0;
  double SG=pow(2.0,p), SC=0;               /* t=0 term */
  uint64_t half=(q-1)/2;
  for(uint64_t t=1;t<=half;t++){
    double pg=1, pc=1;
    for(int r=0;r<p;r++){ uint64_t v=x[r]+P[r]; if(v>=q) v-=q; x[r]=v; pg*=gt[v]; if(want_c) pc*=ct[v]; }
    SG+=2*pg; if(want_c && (t%p)) SC+=2*pc;
  }
  *sg=SG; *sc=SC;
}
int main(int argc,char**argv){
  const char*mode=argv[1]; int p=atoi(argv[2]); int j=atoi(argv[3]);
  double ref=pow(2/M_PI,p);
  if(!strcmp(mode,"all")){
    uint64_t q=ipow(p,j-1); double*gt=malloc(q*8); for(uint64_t x=0;x<q;x++) gt[x]=2.0-(M_PI/2)*fabs(sin(M_PI*(double)x/(double)q));
    uint64_t ncl=q/p; double*R=malloc(ncl*8);
    #pragma omp parallel for schedule(dynamic,16)
    for(uint64_t i=0;i<ncl;i++){ uint64_t P[64]; prods(p,(uint64_t)p*i,q,P); double sg,sc; pass(p,q,P,gt,NULL,&sg,&sc,0); R[i]=sg/(double)q; }
    for(uint64_t i=0;i<ncl;i++) printf("%llu %.9f\n",(unsigned long long)(p*i),R[i]);
  } else {
    double T=atof(argv[4]); FILE*f=fopen(argv[5],"r"); uint64_t n0; double R; uint64_t*par=malloc(8*200000); int np=0;
    while(fscanf(f,"%llu %lf",(unsigned long long*)&n0,&R)==2) if(R>T) par[np++]=n0; fclose(f);
    uint64_t qprev=ipow(p,j-1), q=ipow(p,j);
    double*gt=malloc(q*8), *ct=malloc(q*8);
    for(uint64_t x=0;x<q;x++){ gt[x]=2.0-(M_PI/2)*fabs(sin(M_PI*(double)x/(double)q)); ct[x]=fabs(cos(M_PI*(double)x/(double)q)); }
    long nk=(long)np*p; double*Rk=malloc(nk*8), *Mk=malloc(nk*8); uint64_t*Nk=malloc(nk*8);
    double units=(double)(q-q/p);
    #pragma omp parallel for schedule(dynamic,1)
    for(long idx=0;idx<nk;idx++){ uint64_t c=par[idx/p]+(uint64_t)(idx%p)*qprev; uint64_t P[64]; prods(p,c,q,P);
      double sg,sc; pass(p,q,P,gt,ct,&sg,&sc,1); Rk[idx]=sg/(double)q; Mk[idx]=sc/units/ref; Nk[idx]=c; }
    double mxR=0,mxM=0; uint64_t aR=0,aM=0;
    for(long i=0;i<nk;i++){ printf("%llu %.9f %.9f\n",(unsigned long long)Nk[i],Rk[i],Mk[i]); if(Rk[i]>mxR){mxR=Rk[i];aR=Nk[i];} if(Mk[i]>mxM){mxM=Mk[i];aM=Nk[i];} }
    fprintf(stderr,"p=%d j=%d T=%.4f: %d parent classes mod p^%d above T, %ld children mod p^%d.  max R_%d(child)=%.6f at n0=%llu;  max m_%d/(2/pi)^p (child)=%.6f at n0=%llu\n",
      p,j,T,np,j-1,nk,j,j+1,mxR,(unsigned long long)aR,j,mxM,(unsigned long long)aM);
  }
  return 0;
}
