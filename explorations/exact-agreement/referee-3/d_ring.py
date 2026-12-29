"""Periodic chain. U(T)=E_{M-1}...E_1 exp(-i H_ring T_1), E_j evolves the open segment of blocks j+1..M.
Is the advance of the first clock still local from both sides? tent clocks, slopes +-delta (v=1)."""
import numpy as np
from common import *
def run(N,ell,d,shape):
    h=hop(N); h[0,-1]=h[-1,0]=.5; c=Chain(h,ell); M=c.M; m=np.arange(M)
    T=d*ell*(np.minimum(m,M-m) if shape=="tent" else np.random.default_rng(3).permutation(np.r_[np.ones(M//2),-np.ones(M-M//2)]).cumsum())
    res=[]
    for x in (0,3,M-3):
        a=c.advance(T,x); r=[]
        for n in (20,40,N//2-ell-1):
            ctr=x*ell+ell//2; dist=np.abs((np.arange(N)-ctr+N//2)%N-N//2); near=dist<=n
            b=a.copy(); b[np.ix_(near,near)]=0; r.append("%.0e"%np.linalg.norm(b,2))
        res.append(r)
    return res
for N in (120,240):
  for shape in ("tent","rand"):
    for d in (.5,.8,.9,1.2): print(N,shape,d,run(N,4,d,shape),flush=True)
