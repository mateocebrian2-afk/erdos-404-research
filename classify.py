import sys
from exactM import M_exact, vfact
from dfs404 import search
p=int(sys.argv[1]); A=int(sys.argv[2]); Kbfs=int(sys.argv[3]); Kdfs=int(sys.argv[4])
for a in range(1,A+1):
    r=M_exact(a,p,Kbfs)
    if r[0]=='=':
        print(f"{p}\t{a}\t{vfact(a,p)}\t=\t{r[1]}",flush=True); continue
    res,nodes,best=search(a,p,Kdfs,maxnodes=2*10**5)
    if res is not None:
        print(f"{p}\t{a}\t{vfact(a,p)}\t>=\t{Kdfs}",flush=True)
    else:
        lo = r[1]
        print(f"{p}\t{a}\t{vfact(a,p)}\t>=\t{max(lo,best)}\t(dfs {'exhausted' if nodes<2*10**5 else 'capped'} at K={Kdfs}: M<{Kdfs} if exhausted)",flush=True)
