/* Memory-light exhaustive search for M(a,2): depth-first over the same tree as bfs2.c (no merging of equal states).
   Memory is one state per level instead of a whole generation.  Usage: dfs2 a H [report_nodes [level_counts_file]]  (level counts = number of on-track partial sums per block)
   Output: "M(a,2) = v" if every branch dies before precision H runs out, else "M(a,2) >= ...". */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128;
static void mask_top(uint64_t*x,long R){ long n=(R+63)/64; if(R%64) x[n-1]&=((uint64_t)1<<(R%64))-1; }
static void mulsmall(uint64_t*dst,const uint64_t*src,uint64_t m,long R){ long n=(R+63)/64; u128 c=0; for(long i=0;i<n;i++){ u128 t=(u128)src[i]*m+c; dst[i]=(uint64_t)t; c=t>>64;} mask_top(dst,R); }
typedef struct { long j,vN,R; int d; uint64_t *O,*U; int next; } Frame;
int main(int argc,char**argv){
  long a=atol(argv[1]), H=atol(argv[2]); long rep=argc>3?atol(argv[3]):0;
  long cap=1024; Frame*st=calloc(cap,sizeof(Frame)); long top=0;
  long j=a/2, vN=0; for(long m=2;m<=2*j;m++){ long t=m; while(t%2==0){vN++;t/=2;} }
  long R=H-vN; long nw=(R+63)/64;
  st[0].j=j; st[0].vN=vN; st[0].R=R; st[0].O=calloc(nw+1,8); st[0].U=calloc(nw+1,8); st[0].O[0]=1;
  for(long m=2;m<=2*j;m++){ long t=m; while(t%2==0) t/=2; mulsmall(st[0].O,st[0].O,(uint64_t)t,R); }
  { long t=j+1; int h=0; while(t%2==0){h++;t/=2;} st[0].d=1+h; }
  st[0].next=0;
  long best=-1, maxdepth=0; long lcap=1<<16; unsigned long long *lev=calloc(lcap,8); unsigned long long nodes=0; int exhausted=0; long exh_v=0;
  uint64_t *x=calloc(nw+2,8), *tmp=calloc(nw+2,8);
  while(top>=0){
    Frame*f=&st[top];
    /* children of frame f: the admissible s for this frame */
    int ks[2], nk;
    if(top==0){ if(a%2==0){ks[0]=1;ks[1]=3;nk=2;} else {ks[0]=2;nk=1;} }
    else if((f->U[0]&1)==0){ks[0]=0;ks[1]=3;nk=2;} else {ks[0]=1;ks[1]=2;nk=2;}
    if(f->next>=nk){ top--; continue; }
    if(f->R<=f->d+1){ exhausted=1; if(f->vN>exh_v) exh_v=f->vN; top--; continue; }
    int k=ks[f->next++]; nodes++;
    uint64_t sv[4]={0,1,(uint64_t)(2*f->j+1),(uint64_t)(2*f->j+2)};
    long n=(f->R+63)/64;
    mulsmall(tmp,f->O,sv[k],f->R);
    uint64_t c=0; for(long w=0;w<n;w++){ u128 s=(u128)f->U[w]+tmp[w]+c; x[w]=(uint64_t)s; c=(uint64_t)(s>>64);} mask_top(x,f->R);
    int d=f->d; uint64_t low=x[0]&(((uint64_t)1<<d)-1);
    if(low){ long val=f->vN+__builtin_ctzll(low); if(val>best) best=val; continue; }
    /* push child */
    if(top+1>=cap){ cap*=2; st=realloc(st,cap*sizeof(Frame)); memset(st+cap/2,0,(cap/2)*sizeof(Frame)); f=&st[top]; }
    Frame*g=&st[top+1];
    long R2=f->R-d, n2=(R2+63)/64;
    if(!g->U){ g->U=calloc(n2+1,8); g->O=calloc(n2+1,8);
      long tt=f->j+1; int hh=0; while(tt%2==0){hh++;tt/=2;}
      g->j=f->j+1; g->vN=f->vN+d; g->R=R2;
      mulsmall(g->O,f->O,(uint64_t)(2*f->j+1)*(uint64_t)tt,R2);
      long t2=g->j+1; int h2=0; while(t2%2==0){h2++;t2/=2;} g->d=1+h2; }
    for(long w=0;w<n2;w++){ uint64_t lo=x[w]>>d, hi=(w+1<n)?(x[w+1]<<(64-d)):0; g->U[w]=lo|hi; }
    mask_top(g->U,R2); g->next=0; top++;
    if(top>=lcap){ lev=realloc(lev,2*lcap*8); memset(lev+lcap,0,lcap*8); lcap*=2; } lev[top]++;
    if(top>maxdepth) maxdepth=top;
    if(rep && nodes%rep==0) fprintf(stderr,"  nodes %llu depth %ld max depth %ld (v=%ld) best %ld\n",nodes,top,maxdepth,st[maxdepth].vN,best);
  }
  if(argc>4){ FILE*fp=fopen(argv[4],"w"); for(long L=1;L<=maxdepth;L++) fprintf(fp,"%ld %llu\n",L,lev[L]); fclose(fp);} 
  if(exhausted) printf("M(%ld,2) >= %ld  (precision H=%ld exhausted; best finished value %ld; %llu nodes)\n",a,exh_v,H,best,nodes);
  else printf("M(%ld,2) = %ld  (exhaustive depth-first; %llu nodes, %ld levels)\n",a,best,nodes,maxdepth);
  return 0;
}
