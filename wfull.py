# Is W_N "full", i.e. do subset sums of {n!/p^{v(N!)} : N<=n<D} cover all residues mod p^{v(D!)-v(N!)} for each D?
import sys, numpy as np, math
def vfact(n,p):
    s=0
    while n: n//=p; s+=n
    return s
p=int(sys.argv[1]); N=int(sys.argv[2]); Hmax=int(sys.argv[3])
L0=vfact(N,p)
Mfull=p**Hmax
R=np.zeros(Mfull,dtype=bool); R[0]=True
f=math.factorial(N)
n=N
res=[]
while True:
    # add element n
    e=(f//p**L0)%Mfull
    R=R|np.roll(R,e)
    n+=1; f*=n
    if n%p==0:
        H=vfact(n,p)-L0
        if H>Hmax: break
        # coverage mod p^H: fold R mod p^H
        cov=R.reshape(-1,p**H).any(axis=0).mean()
        res.append((n,H,cov))
for (D,H,c) in res: print(f"D={D} H={H} coverage={c:.6f}")
