"""Independent check of bfs2.py: same exhaustive search, but the states are the raw sums T mod 2^H
(no normalisation, no odd parts, no inverses).  The factorials are carried as F = n! mod 2^H.
Also records parent pointers, rebuilds a set S attaining the maximum and verifies it with exact integers.
Usage: bfs2_T.py a H"""
import sys
from array import array
def v2(x): return (x & -x).bit_length()-1
def vfact2(n):
    s=0
    while n: n//=2; s+=n
    return s
def run(a,H):
    mask=(1<<H)-1
    j=a//2
    F=1
    for m in range(2,2*j+1): F=F*m&mask            # F = (2j)! mod 2^H
    cur=[0]; idx=None; par=[]; ch=[]; best=(-1,None)
    blk=0
    while cur:
        N=2*j; Fa=F; Fb=F*(N+1)&mask               # (2j)!, (2j+1)!
        vnext=vfact2(N+2)
        if vnext>=H-1: return ('>=',vnext,best[0],len(cur))
        if blk==0: choices=[(1,Fa),(3,(Fa+Fb)&mask)] if a%2==0 else [(2,Fb)]
        else: choices=[(0,0),(1,Fa),(2,Fb),(3,(Fa+Fb)&mask)]
        low=(1<<vnext)-1
        nxt=[]; seen={}; P=array('i'); C=array('b')
        for i,T in enumerate(cur):
            for c,add in choices:
                x=(T+add)&mask
                if x&low==0:
                    if x not in seen:
                        seen[x]=len(nxt); nxt.append(x); P.append(i); C.append(c)
                else:
                    val=v2(x)
                    if val>best[0]: best=(val,(blk,i,c))
        par.append(P); ch.append(C)
        F=Fb*(N+2)&mask; j+=1; blk+=1; cur=nxt
    # rebuild the set attaining the best value
    val,(b,i,c)=best
    j0=a//2; S=[]
    def addchoice(blockno,c):
        n=2*(j0+blockno)
        if c&1: S.append(n)
        if c&2: S.append(n+1)
    addchoice(b,c)
    while b>0:
        c=ch[b-1][i]; i2=par[b-1][i]; addchoice(b-1,c); i=i2; b-=1
    S.sort()
    return ('=',val,S)
if __name__=="__main__":
    a=int(sys.argv[1]); H=int(sys.argv[2])
    r=run(a,H)
    if r[0]=='=':
        val,S=r[1],r[2]
        assert S[0]==a
        # exact verification
        tot=0; f=1; Sset=set(S)
        for n in range(1,S[-1]+1):
            f*=n
            if n in Sset: tot+=f
        if a==1 or 0 in Sset: pass
        print(f"a={a}: M(a,2) = {val}; witness |S|={len(S)}, max S={S[-1]}, exact v2(sum)={v2(tot)}")
    else:
        print(a,r)
