import sys,itertools
from dfs404 import search, vfact
p=int(sys.argv[1]); a=int(sys.argv[2]); K=int(sys.argv[3])
res,nodes,best=search(a,p,K)
S=sorted([a]+[m for X in res for m in X])
M=p**(K+50)
def v(x):
    if x==0: return 10**9
    c=0
    while x%p==0: x//=p; c+=1
    return c
fact=[1]
for i in range(1,max(S)+p*p+2): fact.append(fact[-1]*i%M)
# examine each jump D with v_p(D)>=2, D<=max(S)
Sset=set(S)
print("D  s  | chosen in last layer [D-p,D) | #subsets of last layer that work given incoming | v(incoming tail)")
for D in range(p*p, max(S)+1, p):
    s=v(D)
    if s<2: continue
    L=vfact(D-1,p)
    T=sum(fact[n] for n in S if n<D-p)%M   # incoming before last layer
    last=list(range(D-p,D))
    chosen=[n for n in last if n in Sset]
    ok=0
    for r in range(p+1):
        for X in itertools.combinations(last,r):
            if v(T+sum(fact[n] for n in X))>=L+s: ok+=1
    tin=v(T)-L
    print(f"{D:5d} {s} | {[n-D for n in chosen]} | {ok}/{2**p} | incoming v-L = {tin}")
