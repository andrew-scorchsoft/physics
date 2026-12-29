"""Nearest-neighbour hopping E=cos k, v=1. Check formula for advance, then tails vs tilt, size, block, sign pattern."""
import numpy as np
from common import *
rng=np.random.default_rng(1)
c=Chain(hop(24),2); T=np.cumsum(rng.uniform(-1.5,1.5,c.M)); x=4; e=1e-5
Tp=T.copy();Tp[x]+=e;Tm=T.copy();Tm[x]-=e
fd=1j*(c.U(Tp)-c.U(Tm))/(2*e)@c.U(T).conj().T
print("advance formula vs finite difference",np.linalg.norm(fd-c.advance(T,x)))
print("flat clocks",np.linalg.norm(c.U(np.full(c.M,3.3))-evo(c.h,3.3)))
def pat(kind,M,s):
    if kind=="+": d=np.full(M,s)
    if kind=="-": d=np.full(M,-s)
    if kind=="zig": d=s*(-1)**np.arange(M)
    if kind=="rand": d=s*rng.choice([-1,1],M)
    d[0]=0; return np.cumsum(d)
print("tail norm at distance (sites) 40,80,160 from the block; x=2")
for ell in (1,4,10):
  for N in (120,240):
    c=Chain(hop(N),ell)
    for kind in ("+","-","zig","rand"):
      r=[]
      for d in (0.5,0.8,0.9,0.95,1.05,1.2):
        t=c.tails(c.advance(pat(kind,c.M,d*ell),2),2)
        r.append(" ".join("%.0e"%t[q//ell] if q//ell<len(t) else "  -  " for q in (40,80,160)))
      print(ell,N,kind,"| "+" | ".join(r),flush=True)
print("columns: delta*v = 0.5 0.8 0.9 0.95 1.05 1.2")
