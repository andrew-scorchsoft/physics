"""Attack on the lemma behind theorem 3: is max |H(B)| over all b x c patterns B reached at c equal disjoint blocks?
Hill climb from many starts, moving middle elements between neighbourhood types. H by capped transfer."""
import numpy as np, itertools, sys
from math import comb
rng=np.random.default_rng(1)
def setup(be,c,mode):
    z=np.exp(-2j*np.pi*be); f=np.array([[1+z,z][mode],z**-9,z**16,z**-8,1]); return z,f
def shift(V,ty,c):
    for y in range(c):
        if ty>>y&1:
            V=np.moveaxis(V,y,0);U=np.empty_like(V);U[0]=0;U[1:4]=V[:3];U[4]=V[3]+V[4];V=np.moveaxis(U,0,y)
    return V
def H(cnt,z,f,c):
    V=np.zeros((5,)*c,complex);V[(0,)*c]=1
    for ty,n in cnt.items():
        for _ in range(n): V=V+z*shift(V,ty,c)
    for _ in range(c): V=np.tensordot(V,f,axes=([0],[0]))
    return abs(V)
def climb(be,c,s,mode,starts):
    z,f=setup(be,c,mode); b=c*s; T=1<<c; best=0;arg=None
    ref=H({1<<y:s for y in range(c)},z,f,c)
    for st in range(starts):
        p=rng.dirichlet(np.ones(T)*[0.1,0.3,1][st%3]); k=rng.multinomial(b,p); cur={t:int(k[t]) for t in range(T) if k[t]}
        v=H(cur,z,f,c)
        while True:
            cand=[]
            for t in list(cur):
                for u in range(T):
                    if u!=t:
                        for q in {1,cur[t]}:
                            n=dict(cur);n[t]-=q
                            if not n[t]: del n[t]
                            n[u]=n.get(u,0)+q; cand.append((H(n,z,f,c),n))
            m=max(cand,key=lambda x:x[0])
            if m[0]<=v*(1+1e-12): break
            v,cur=m
        if v>best: best,arg=v,cur
    return best/ref,arg
if __name__=="__main__":
    for c,ss,starts in ((2,(4,6,8,12,20),12),(3,(6,10,16),6)):
        for s in ss:
            for be in (0.35,0.41,0.45,0.53):
                r,a=climb(be,c,s,1,starts); print("c=%d s=%d beta/pi %.2f  best |H|/|h(s)|^c = %.6f at"%(c,s,be,r),a,flush=True)
