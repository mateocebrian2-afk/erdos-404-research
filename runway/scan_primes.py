"""For each prime p, find for g = 1, 2, ... the shortest runway w (<= p blocks) whose subset sums cover Z/p^(w-1+g)
for every configuration c mod p^(w-1), using runway_cover2 (exact bitsets).  Stops when no admissible w fits the
memory limit or the time limit.  Usage: scan_primes.py LIMIT_BITS TIMEOUT p1 p2 ..."""
import sys, subprocess, math
LIMIT=float(sys.argv[1]); TL=int(sys.argv[2]); primes=[int(x) for x in sys.argv[3:]]
for p in primes:
    wprev=1; best=[]
    for g in range(1,40):
        ok=None
        for w in range(wprev,p+1):
            M=w-1+g; N=p**M
            if N>LIMIT: break
            if p*w < M*math.log2(p): continue          # fewer subsets than residues: impossible
            try:
                out=subprocess.run(["./runway_cover2",str(p),str(g),str(w),"0",str(p**(w-1)),"23","1"],capture_output=True,text=True,timeout=TL).stdout
            except subprocess.TimeoutExpired:
                print(f"p={p} g={g} w={w}: timeout {TL}s",flush=True); ok=None; break
            summ=[l for l in out.splitlines() if l.startswith("SUMMARY")][-1]
            print(f"p={p} g={g} w={w} modulus p^{M}: {summ}",flush=True)
            if "ALL FULL" in summ: ok=w; break
        if ok is None:
            print(f"RESULT p={p}: every gate of depth <= {g-1} transparent; runways {best}",flush=True); break
        best.append((g,ok)); wprev=ok
