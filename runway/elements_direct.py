import sys
p,g,w=13,7,3; c=int(sys.argv[1]); M=w-1+g; mod=p**M
cc=c if c>0 else c+169
j0=cc*p**(g-1)-w; prod=1; out=[]
for n in range(j0*p,(j0+w)*p):
    if n>j0*p: prod=prod*n%mod
    out.append(prod)
print("\n".join(map(str,out)))
