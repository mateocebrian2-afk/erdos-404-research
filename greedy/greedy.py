"""Greedy rules without backtracking: at each block choose the first subset (in a fixed order) that keeps
the partial sum divisible by the next attainable power of p. Report how far each rule survives."""
import sys, itertools
def vfact(n,p):
    s=0
    while n: n//=p; s+=n
    return s
def run(p,a,K,order):
    M=p**K
    # blocks above a
    layers=[]; n=a+1
    while vfact(n,p)<K:
        v=vfact(n,p)
        if layers and layers[-1][0]==v: layers[-1][1].append(n)
        else: layers.append((v,[n]))
        n+=1
    f=1; fact={}
    for i in range(1,n+1): f=f*i%M; fact[i]=f
    T=fact[a]
    for i,(v,ns) in enumerate(layers):
        need=layers[i+1][0] if i+1<len(layers) else K
        subs=[]
        for r in range(len(ns)+1):
            for X in itertools.combinations(ns,r): subs.append(X)
        subs=order(subs,ns)
        ok=False
        for X in subs:
            T2=(T+sum(fact[m] for m in X))%M
            if T2%p**need==0: T=T2; ok=True; break
        if not ok: return v, ns[0]
    return K, None
orders={
 'small_first': lambda subs,ns: sorted(subs,key=lambda X:(len(X),X)),
 'large_first': lambda subs,ns: sorted(subs,key=lambda X:(-len(X),X)),
 'lex': lambda subs,ns: sorted(subs),
 'revlex': lambda subs,ns: sorted(subs,key=lambda X:tuple(-x for x in X)),
}
p=int(sys.argv[1]); a=int(sys.argv[2]); K=int(sys.argv[3])
for name,o in orders.items():
    lev,n=run(p,a,K,o)
    print(f"p={p} a={a} rule={name}: survived to level {lev}" + (f" (stuck at block starting n={n})" if n else " (reached K)"))
