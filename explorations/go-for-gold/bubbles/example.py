"""Explicit two-black-hole bound state with integer charges: h = +-Re or +-Im of (x0+i)(x1+i)(x2+i), i.e. I4(h) = 1 up to scale."""
import numpy as np,itertools
from fractions import Fraction as F
from core import *
rng=np.random.default_rng(0); O=np.einsum('a,b,c',[1,1j],[1,1j],[1,1j]); best=None
name="x0x1x2 x0x1 x0x2 x0 x1x2 x1 x2 1".split()
def sym(p0,p,q,q0):
    g=np.zeros((2,2,2)); 
    for i in range(2):
        for j in range(2):
            for k in range(2): g[i,j,k]=[p0,p,q,q0][i+j+k]
    return g
L=[]
for v in itertools.product(range(-2,3),repeat=4):
    g=sym(*v).astype(float); t=T(g,g)
    if t[0,0]>0 and np.linalg.det(t)>1e-9: L.append(g)
print(len(L),"small black-hole charges with three equal charges")
for i,j in itertools.combinations(range(len(L)),2):
    G=[L[i],L[j]]; g12=symp(*G)
    if abs(g12)<.5: continue
    for c in (1,1j,-1,-1j,(3+4j)/5,(4+3j)/5,(3-4j)/5,(4-3j)/5,-(3+4j)/5,-(4+3j)/5,-(3-4j)/5,-(4-3j)/5):
        h=(c*O).real; a,b=symp(G[0],h),symp(G[1],h)
        if abs(a+b)>1e-9 or abs(a)<1e-9: continue
        r=-g12/a
        if r<=0: continue
        w=np.linalg.eigvalsh(Mcal(G,h,np.array([[0,0,0],[0,0,r]]))); c2=(np.abs(np.array(G)).sum()+(0 if abs(c.real*c.imag)<1e-9 else 3),)
        if w[0]>1e-6 and (best is None or c2<best[0]): best=(c2,G,h,r,w)
c,G,h,r,w=best; X=np.array([[0,0,0],[0,0,r]])
show=lambda g:" + ".join("%g %s"%(v,n) for v,n in zip(g.ravel(),name) if v)
print("h  =",show(h)); [print("G%d ="%(k+1),show(g)," I4 =",round(np.linalg.det(T(g,g)),4)," T=",T(g,g).tolist()) for k,g in enumerate(G)]
print("<G1,G2> =",symp(*G)," <G1,h> =",symp(G[0],h)," r12 =",F(r).limit_denominator(100)," I4(h) =",np.linalg.det(T(h,h)))
print("Mcal =\n",Mcal(G,h,X),"\neigenvalues",w)
p=points(X,np.random.default_rng(1),400000,-4,4); H,ra=Hat(G,h,X,p); I4=np.linalg.det(Sq(H)); w2=(omega(G,X,p)**2).sum(1)
b=np.sqrt(np.linalg.det(T(h,h)))+sum(np.sqrt(np.linalg.det(T(g,g)))/ra[:,k]**2 for k,g in enumerate(G))
print("sampled: min I4",I4.min()," max w2/I4",(w2/I4).max()," min sqrt(I4-w2)/bound",(np.sqrt(I4-w2)/b).min())
print("total I4 =",np.linalg.det(T(G[0]+G[1],G[0]+G[1])))
