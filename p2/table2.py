import sys, time, signal
from bfs2 import run
lo,hi,H,tl=map(int,sys.argv[1:5]); step=int(sys.argv[5]) if len(sys.argv)>5 else 1
class TO(Exception): pass
def handler(s,f): raise TO()
signal.signal(signal.SIGALRM,handler)
for a in range(lo,hi+1,step):
    t=time.time(); signal.alarm(tl)
    try:
        r=run(a,H); signal.alarm(0)
        if r[0]=='=': print(f"{a}\t{r[1]}\texact\tmaxpop={r[2]}\tblocks={r[3]}\t{time.time()-t:.1f}s",flush=True)
        else: print(f"{a}\t>={r[1]}\tprecision H={H} exhausted, population {r[3]}\t\t\t{time.time()-t:.1f}s",flush=True)
    except TO:
        print(f"{a}\t?\ttimeout {tl}s",flush=True)
