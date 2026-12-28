"""Independent check: exact integer sum of n! over S, then exact p-adic valuation by repeated division."""
import sys, json
for fn in sys.argv[1:]:
    c=json.load(open(fn)); p,a,K,S=c["p"],c["a"],c["K"],c["S"]
    assert S==sorted(set(S)) and S[0]==a and all(isinstance(x,int) and x>=1 for x in S)
    N=max(S); Sset=set(S); f=1; tot=0
    for n in range(1,N+1):
        f*=n
        if n in Sset: tot+=f
    # valuation via divide-and-conquer on powers of p
    v=0; x=tot; pw=[p]
    while pw[-1]**2 <= x: pw.append(pw[-1]**2)
    for i in range(len(pw)-1,-1,-1):
        q,r=divmod(x,pw[i])
        if r==0: x=q; v+=2**i
    # finish linearly
    while x%p==0: x//=p; v+=1
    print(f"{fn}: p={p}, min S={a}, |S|={len(S)}, max S={N}, v_p(sum)={v}  -> {'OK' if v>=K else 'FAIL'} (claimed >= {K})")
