"""Exact eigenvalues, any strength of watching. Two jobs.
(1) recheck the weak-watching winner of r2 (d=3, no tick killed, all three beat the limit).
(2) same-fraction search at finite strength: every tick has W=(1-e)w, and we minimise the worst G/sqrt(w^2-W^2)."""
import numpy as np, sys
from scipy.optimize import minimize
from r3_lib import ticks, unpack
d=3;x=np.load(sys.argv[1]+"/b310.npy");E,Ls=unpack(x,3,1)
L=Ls[0]-np.trace(Ls[0])/3*np.eye(3);L/=np.linalg.norm(L,2)
print("weak winner: E =",np.round(E,5));print("L =\n",np.round(L,4))
for s in (.03,.1,.2,.3,.4):
    w,W,G=ticks(E,[s*L]);print(f" s={s}: slowdown e={np.round(1-W/w,6)} rate={np.round(G,6)} ratio={np.round(G/np.sqrt(np.maximum(w*w-W*W,1e-30)),4)}")
rng=np.random.default_rng(9)
def cost(x,d,m,deg,smin):
    E,Ls=unpack(x,d,m)
    if deg: E=np.array([0]*(d-1)+[1.])
    w,W,G=ticks(E,Ls)
    if deg: w,W,G=w[-(d-1):],W[-(d-1):],G[-(d-1):]
    e=1-W/w
    if W.min()<1e-3: return 50.
    r=G/np.sqrt(np.maximum(w*w-W*W,1e-9))
    return np.log(np.sum(np.exp(40*np.clip(r,0,15))))/40+200*np.std(e)**2/(np.mean(e)**2+1e-12)+100*max(0,smin-np.mean(e))
print("same-fraction search, exact eigenvalues")
for d,m,deg,n in [(3,1,0,25),(3,2,0,12),(3,1,1,25),(3,2,1,12),(4,1,1,10)]:
  for smin in (.01,.2):
    b=(99,None)
    for t in range(n):
        x=np.concatenate([rng.normal(size=d-1),rng.normal(size=m*d*d)*10**rng.uniform(-1,.5)])
        r=minimize(cost,x,args=(d,m,deg,smin),method="Nelder-Mead" if d==3 and m==1 else "Powell",options=dict(maxfev=5000 if m==1 else 6000,adaptive=True) if d==3 and m==1 else dict(maxfev=6000))
        if r.fun<b[0]: b=(r.fun,r.x)
    E,Ls=unpack(b[1],d,m)
    if deg:E=np.array([0]*(d-1)+[1.])
    w,W,G=ticks(E,Ls)
    if deg: w,W,G=w[-(d-1):],W[-(d-1):],G[-(d-1):]
    print(f" d={d} jumps={m} {'levels 0..0,1' if deg else 'free levels'} e>={smin}: e={np.round(1-W/w,4)} ratio={np.round(G/np.sqrt(np.maximum(w*w-W*W,1e-30)),4)}",flush=True)
