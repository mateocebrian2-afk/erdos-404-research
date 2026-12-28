# fraction of incoming states that can cross a jump at D using the last w layers [D - w p, D)
import sys, numpy as np, math
def vfact(n,p):
    s=0
    while n: n//=p; s+=n
    return s
def frac(p,D,w,cap=3*10**8):
    j0=D//p - w; n0=j0*p
    L0=vfact(n0,p); H=vfact(D,p)-L0
    if p**H>cap: return None,H
    M=p**H
    R=np.zeros(M,dtype=bool); R[0]=True
    f=math.factorial(n0)
    for n in range(n0,D):
        if n>n0: f*=n
        e=(f//p**L0)%M
        R=R|np.roll(R,e)
    return R.sum()/M,H
p=int(sys.argv[1])
for D in [int(x) for x in sys.argv[2].split(',')]:
    out=[]
    for w in range(1,40):
        fr,H=frac(p,D,w)
        if fr is None: break
        out.append(f"w={w}(H={H}):{fr:.4f}")
    print(f"p={p} D={D} v(D)={ (lambda d: next(k for k in range(60) if d%p**(k+1)))(D)}: "+"  ".join(out),flush=True)
