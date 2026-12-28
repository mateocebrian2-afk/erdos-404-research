# Independent check of runway_cover: build the runway from exact factorials at an actual deep point D = c p^g,
# normalise by (j0 p)!, and test subset-sum coverage modulo p^M with a plain Python set.
import sys, math
p,g,w=map(int,sys.argv[1:4])
M=w-1+g; mod=p**M
for c in range(1,p):
    D=c*p**g; j0=D//p-w
    base=math.factorial(j0*p)
    E=[(math.factorial(n)//base)%mod for n in range(j0*p,(j0+w)*p)]
    S={0}
    for e in E: S|={(s+e)%mod for s in S}
    print(f"p={p} g={g} w={w} D={D}: covered {len(S)}/{mod}")
