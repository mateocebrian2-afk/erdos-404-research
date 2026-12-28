# First gate for a = 13j + r (least index a).  The partial block [a, 13(j+1)) contributes (13j)! * P_r(j) (forced)
# plus any subset of (13j)! * P_s(j), r < s <= 12.  Report, for an ordinary first gate (13 does not divide j+1)
# and for a depth-2 first gate (j+1 = 13*unit), whether the gate is passed, and otherwise the best valuation gain.
p=13
def P(r,jp,mod):
    x=1
    for t in range(1,r+1): x=x*(jp+t)%mod
    return x
def best(r,jp,K):
    mod=p**K
    sums={P(r,jp,mod)}
    for s in range(r+1,p):
        e=P(s,jp,mod); sums|={(x+e)%mod for x in sums}
    def v(x):
        if x==0: return K
        k=0
        while x%p==0: x//=p; k+=1
        return k
    return max(v(x) for x in sums)
for r in range(p):
    o=best(r,0,1)          # ordinary: only residues mod 13 matter (jp = 0 mod 13 suffices)
    d=best(r,-13,2)        # depth 2: jp = -13 mod 169
    print(f"r={r:2d}  ordinary gate (needs 1): {'PASS' if o>=1 else 'FAIL, gain 0'}   depth-2 gate (needs 2): {'PASS' if d>=2 else 'FAIL, gain %d'%d}")
