import sys
from dfs404 import search
p=int(sys.argv[1]); a=int(sys.argv[2]); lo=int(sys.argv[3]); hi=int(sys.argv[4])  # lo achievable, hi not
while hi-lo>1:
    mid=(lo+hi)//2
    res,nodes,best=search(a,p,mid,maxnodes=10**8)
    if res is not None: lo=mid
    else:
        assert nodes<10**8, "not exhaustive"
        hi=mid
print(f"M({a},{p}) = {lo} (exhaustive DFS: K={lo} achievable, K={hi} impossible)")
