import sys, json
from dfs404 import search
p=int(sys.argv[1]); a=int(sys.argv[2]); K=int(sys.argv[3])
res,nodes,best=search(a,p,K,maxnodes=10**7)
assert res is not None, "no certificate"
S=sorted([a]+[m for X in res for m in X])
json.dump({"p":p,"a":a,"K":K,"S":S},open(f"certificates/cert_p{p}_a{a}_K{K}.json","w"))
print(f"p={p} a={a} K={K}: |S|={len(S)} max={max(S)} nodes={nodes}")
