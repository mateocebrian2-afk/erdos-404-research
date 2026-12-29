import sys; sys.path.insert(0,'/home/claude/erdos-404-research')
from exactM import exists, vfact
p=13
for a in [7,8,9,10,11,12,22,23,25,163,164,165,166,168,162,167]:
    v0=vfact(a,p); res=[]
    for K in range(v0, v0+4):
        res.append((K,exists(a,p,K)))
    last=max([K for K,ok in res if ok], default=None)
    print(a, "v(a!)=",v0, res, "-> M =", last if last<v0+3 else f">= {v0+3}")
