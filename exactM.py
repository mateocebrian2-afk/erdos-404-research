"""Exact M(a,p) = sup v_p(sum of distinct factorials with least index a), or a certified lower bound.
For each K we run an exhaustive DFS (memoised on (layer, state)) for a set S, min S = a, with v_p(sum) >= K.
Success at K = Kcap gives M >= Kcap (certificate set printed by dfs404). Failure at K gives M = K-1 exactly."""
import sys, itertools
from functools import lru_cache
def vfact(n,p):
    s=0
    while n: n//=p; s+=n
    return s
def exists(a,p,K,maxstates=2*10**5):
    M=p**K
    layers=[]; n=a+1
    while vfact(n,p)<K:
        v=vfact(n,p)
        if layers and layers[-1][0]==v: layers[-1][1].append(n)
        else: layers.append((v,[n]))
        n+=1
    f=1; fact={}
    for i in range(1,n+1): f=f*i%M; fact[i]=f
    subs=[]
    for (v,ns) in layers:
        s=set()
        for r in range(len(ns)+1):
            for X in itertools.combinations(ns,r): s.add(sum(fact[m] for m in X)%M)
        subs.append(sorted(s))
    nxt=[layers[i+1][0] if i+1<len(layers) else K for i in range(len(layers))]
    # BFS over layers with deduplicated states (exact, exhaustive)
    cur={fact[a]%M}
    first=layers[0][0] if layers else K
    cur={T for T in cur if T%(p**first)==0}
    if not cur: return False, -1
    if not layers: return True, 0
    # condition before first layer: v(a!) must be >= layer0 valuation? a! has valuation v(a!) <= layers[0][0]; constraint applies after adding layer 0
    for i in range(len(layers)):
        need=p**nxt[i]
        new=set()
        for T in cur:
            for s in subs[i]:
                T2=(T+s)%M
                if T2%need==0: new.add(T2)
        cur=new
        if not cur: return False, i
        if len(cur)>maxstates: return None, i   # too many states: inconclusive (but plenty of survivors)
    return True, len(layers)
def M_exact(a,p,Kcap):
    va=vfact(a,p)
    K=va+1
    while K<=Kcap:
        ok,_=exists(a,p,K)
        if ok is None: return ('>=?',K-1)   # state explosion: only M>=K-1 is certified
        if not ok: return ('=',K-1)
        K+=1
    return ('>=',Kcap)
if __name__=="__main__":
    p=int(sys.argv[1]); A=int(sys.argv[2]); Kcap=int(sys.argv[3])
    for a in range(1,A+1):
        r=M_exact(a,p,Kcap)
        print(f"p={p} a={a} v(a!)={vfact(a,p)} M {r[0]} {r[1]}",flush=True)
