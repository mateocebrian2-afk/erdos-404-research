import sys; sys.path.insert(0,'/home/claude/erdos-404-research')
from exactM import exists, vfact
p=13; L=2171; vL=vfact(L,p)
for t0 in [0,5,9,13,17,20,22,25]:
    a=L+t0; v0=vfact(a,p)
    best=None
    for K in range(v0, vL+6):
        ok=exists(a,p,K)[0]
        if not ok: best=K-1; break
    print(f"a={a} (t0={t0}): exact solver M = {best}  -> k = {best-vL}" if best is not None else f"a={a}: >= {vL+5}")
