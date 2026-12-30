"""Fit A_{l1 l2}(t) (exact in t) = P/(1-t) + a0 + a1 t [+a2 t^2]; linear in (1,c3,c3^2,d5)."""
import numpy as np, sys, time
from multiprocessing import Pool
from arcs import A
pts=[(0,0),(1,0),(-1,0),(0,1)]
ts=[-3.5,-2.5,-1.5,-.7,-.2,.3,.6]
hel=[(0,0),(0,1),(1,1),(0,2),(1,2),(2,2)]
def f(j): 
    h,p,t=j; return A(t,h[0],h[1],p[0],p[1],R=40.,n=12).real
if __name__=="__main__":
    jobs=[(h,p,t) for h in hel for p in pts for t in ts]; t0=time.time()
    with Pool(4) as P: r=np.array(P.map(f,jobs)).reshape(len(hel),4,len(ts))
    np.save('A.npy',r); print(time.time()-t0)
    t=np.array(ts)
    for i,h in enumerate(hel):
        v=r[i]; C=np.array([v[0],(v[1]-v[2])/2,(v[1]+v[2])/2-v[0],v[3]-v[0]])
        X=np.array([1/(1-t),t**0,t,t**2,t**3]).T
        for n,c in zip(("1","c3","c3^2","d5"),C):
            sol,res,_,_=np.linalg.lstsq(X,c,rcond=None); print(h,n,np.round(sol,6),"resid",np.abs(X@sol-c).max())
