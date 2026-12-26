"""Same-fraction slowdown, every tick alive, at a CHOSEN small e. Worst ratio G/sqrt(w^2-W^2) vs e."""
import numpy as np, sys
from scipy.optimize import least_squares, minimize
from r3_lib import ticks, unpack
rng=np.random.default_rng(21)
def ev(x,d,deg):
    E,Ls=unpack(x,d,1)
    if deg==1:E=np.array([0]*(d-1)+[1.])
    if deg==2:E=np.arange(d)/(d-1.)
    w,W,G=ticks(E,Ls)
    if deg==1:w,W,G=w[-(d-1):],W[-(d-1):],G[-(d-1):]
    return E,Ls[0],w,W,G
def cost(x,d,deg,t):
    E,L,w,W,G=ev(x,d,deg);e=1-W/w
    if W.min()<1e-3:return 50.
    r=G/(w*np.sqrt(2*t-t*t))
    return np.log(np.sum(np.exp(40*np.clip(r,0,15))))/40+300*np.sum((e/t-1)**2)
for d,deg,name in [(3,1,"levels 0,0,1"),(3,2,"ladder 0,1/2,1"),(3,0,"free levels")]:
  prev=None
  for t in (.35,.2,.1,.05,.02,.01):
    b=(99,None)
    for k in range(10):
        if k<3 and prev is not None: x=prev*np.r_[np.ones(d-1),np.full(d*d,np.sqrt(.6))]*(1+.1*k*rng.normal(size=d-1+d*d))
        else: x=np.r_[rng.normal(size=d-1),rng.normal(size=d*d)*t**.25*rng.uniform(.3,1.5)]
        f=1e9
        for rep in range(3):
            r=minimize(cost,x,args=(d,deg,t),method="Nelder-Mead",options=dict(maxfev=2500,adaptive=True));x=r.x
            if f-r.fun<1e-4: break
            f=r.fun
        if r.fun<b[0]:b=(r.fun,r.x)
    prev=b[1];E,L,w,W,G=ev(b[1],d,deg)
    print(f"{name:15s} e={t}: e={np.round(1-W/w,5)} ratio={np.round(G/np.sqrt(w*w-W*W),4)} E={np.round(E,3)}",flush=True)
    np.save(sys.argv[1]+f"/s{deg}_{t}.npy",b[1])
