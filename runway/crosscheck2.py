# Independent check for large depths: elements are the exact integers n!/(j0 p)! = prod_{m=j0p+1}^{n} m
# taken mod p^M (no closed-form normalisation), coverage by numpy boolean arrays.
import sys, numpy as np
p,g,w,c=map(int,sys.argv[1:5])
M=w-1+g; mod=p**M
j0=c*p**(g-1)-w; assert j0>0
E=[]; prod=1
for n in range(j0*p,(j0+w)*p):
    if n>j0*p: prod=prod*n%mod
    E.append(prod)
R=np.zeros(mod,dtype=bool); R[0]=True
for e in E:
    R|=np.roll(R,e)
print(f"p={p} g={g} w={w} c={c} (D={c*p**g}): covered {int(R.sum())} / {mod}")
