"""Depth-first search for finite sets S of positive integers with min S = a such that
v_p(sum_{n in S} n!) >= K.  Exact arithmetic modulo p^K.  Layers = blocks of n with equal v_p(n!)."""
import sys, random, itertools
sys.setrecursionlimit(100000)
def vfact(n,p):
    s=0
    while n: n//=p; s+=n
    return s
def search(a,p,K,seed=0,maxnodes=10**7):
    rng=random.Random(seed)
    M=p**K
    # build layers above a: list of (valuation, [n...]) for n> a, until valuation >= K
    layers=[]; n=a+1
    while vfact(n,p)<K:
        v=vfact(n,p)
        if layers and layers[-1][0]==v: layers[-1][1].append(n)
        else: layers.append((v,[n]))
        n+=1
    fact={}
    f=1
    for i in range(1,n+1):
        f=f*i%M; fact[i]=f
    nxt=[layers[i+1][0] if i+1<len(layers) else K for i in range(len(layers))]
    def val(x):
        if x%M==0: return K
        c=0
        while x%p==0: x//=p; c+=1
        return c
    subsets=[]
    for (v,ns) in layers:
        subs=[]
        for r in range(len(ns)+1):
            for X in itertools.combinations(ns,r):
                subs.append((sum(fact[m] for m in X)%M,X))
        subsets.append(subs)
    nodes=[0]
    best=[0,None]
    path=[]
    def rec(i,T):
        nodes[0]+=1
        if nodes[0]>maxnodes: return None
        if i==len(layers): return list(path)
        need=nxt[i]
        subs=subsets[i][:]
        rng.shuffle(subs)
        for (s,X) in subs:
            T2=(T+s)%M
            if T2==0 or val(T2)>=need:
                path.append(X)
                if need>best[0]: best[0]=need
                r=rec(i+1,T2)
                if r is not None: return r
                path.pop()
        return None
    # first: T = a! ; layer containing a may include n>a in same block: they are in layers[0] if same valuation
    T0=fact[a] if a in fact else None
    res=rec(0,fact[a])
    return res,nodes[0],best[0]
if __name__=="__main__":
    p=int(sys.argv[1]); a=int(sys.argv[2]); K=int(sys.argv[3])
    res,nodes,best=search(a,p,K)
    if res is None: print(f"p={p} a={a} K={K}: no solution found (nodes {nodes}, best {best})")
    else:
        S=[a]+[m for X in res for m in X]
        print(f"p={p} a={a} K={K}: found |S|={len(S)} max={max(S)} nodes={nodes}")
        print("S =",S)
