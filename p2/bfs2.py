"""Exact M(a,2) by breadth-first search over ALL on-track states (no heuristics, no caps on the population).
Block j = {2j, 2j+1}.  State at N = 2j: U = T_N / 2^{v(N!)} mod 2^R with R = H - v(N!), and O = odd part of N! mod 2^R
(shared by all states).  The block adds O*s with s in {0, 1, 2j+1, 2j+2} (that is, nothing, (2j)!, (2j+1)!, or both).
The gate at 2j+2 has depth d = 1 + v(j+1): the new sum is on track iff U + O*s = 0 mod 2^d; otherwise the set's
value is final: v(N!) + v(U + O*s) (Fact 0).  M(a,2) = max of final values, unless some state survives to precision H.
Usage: bfs2.py a H"""
import sys
def v2(x):
    return (x & -x).bit_length()-1
def run(a,H,report=0):
    j=a//2; vN=0
    for m in range(2,2*j+1):
        t=m
        while t%2==0: vN+=1; t//=2
    R=H-vN; mask=(1<<R)-1
    O=1
    for m in range(2,2*j+1):
        t=m
        while t%2==0: t//=2
        O=O*t&mask
    first = [1,2*j+2] if a%2==0 else [2*j+1]      # forced a (and optionally a+1) in the first block
    states={0}; best=-1; maxpop=1; blocks=0
    while states:
        h=0; t=j+1
        while t%2==0: h+=1; t//=2
        d=1+h
        if R<=d+1:
            return ('>=',vN,best,len(states),maxpop)
        sl = first if blocks==0 else [0,1,2*j+1,2*j+2]
        Os=[O*s&mask for s in sl]
        low=(1<<d)-1; R2=R-d; mask2=(1<<R2)-1
        new=set()
        for U in states:
            for Ok in Os:
                x=(U+Ok)&mask
                if x&low==0:
                    new.add((x>>d)&mask2)
                else:
                    val=vN+v2(x)
                    if val>best: best=val
        O=O*(2*j+1)*t&mask2
        vN+=d; R=R2; mask=mask2; j+=1; blocks+=1
        states=new; maxpop=max(maxpop,len(states))
        if report and blocks%report==0:
            print(f"  block {blocks}: v(N!)={vN} population={len(states)} best={best}",flush=True)
    return ('=',best,maxpop,blocks)
if __name__=="__main__":
    a=int(sys.argv[1]); H=int(sys.argv[2]); rep=int(sys.argv[3]) if len(sys.argv)>3 else 0
    print(a, run(a,H,rep))
