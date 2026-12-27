"""Numerical checks of the quantum and ruliad statements in PROOF.md. Runs in well under a minute."""
import numpy as np
from numpy.polynomial.legendre import leggauss
rng=np.random.default_rng(0)

def rand_dirs(n):
    v=rng.normal(size=(n,3)); return v/np.linalg.norm(v,axis=1)[:,None]

print("1. Three moving observers at 120 degrees. For how many does a link last no longer than for the observer at rest?")
U=np.array([[np.cos(a),np.sin(a),0] for a in (0,2*np.pi/3,4*np.pi/3)])
speed=np.where(rng.random(2_000_000)<.5,1,np.tanh(rng.exponential(3,2_000_000)))
x=rand_dirs(2_000_000)*speed[:,None]                       # links (1,x), slower than light or at light speed
for beta in (0.6,0.79,0.81,0.95,0.9999):
    g=1/np.sqrt(1-beta**2); n=sum((g*(1-beta*x@u)<=1).astype(int) for u in U)
    print("   speed %.4f c: most seen %d, average %.4f (exact symmetry would need at least 1.5)"%(beta,n.max(),n.mean()))

print("2. Weights that can be negative: light-ray spreads f(direction), distance over total |weight|, averaged over boosts")
c,wc=leggauss(60); ph=np.arange(120)*2*np.pi/120
C,P=np.meshgrid(c,ph,indexing="ij"); S=np.sqrt(1-C**2)
pts=np.stack([S*np.cos(P),S*np.sin(P),C],-1).reshape(-1,3); w=(np.outer(wc,np.ones(120))/120/2).ravel()
Us=rand_dirs(150)
for h in (0.3,1,2):
    worst=9
    for t in range(40):
        m=rng.integers(1,6); q=rng.normal(size=(m,3))*rng.uniform(0,5); a=rng.normal(size=m); p=rng.uniform(0,2*np.pi,m)
        f=lambda n: sum(ai*np.cos(n@qi+pi) for ai,qi,pi in zip(a,q,p))
        f0=f(pts); tot=0
        for u in Us:
            cu=pts@u; D=np.cosh(h)-np.sinh(h)*cu                 # inverse boost of the direction, and the Jacobian
            nb=(pts+((np.cosh(h)-1)*cu-np.sinh(h))[:,None]*u)/D[:,None]
            tot+=.5*np.sum(w*np.abs(f(nb)/D**2-f0))
        worst=min(worst,tot/len(Us)/np.sum(w*np.abs(f0)))
    print("   h=%.1f  smallest of 40 random signed spreads %.4f   bound %.4f"%(h,worst,np.tanh(h/2)))

print("3. Quantum amplitude over velocities (Dirac's state, cut off at rapidity R): overlap with its boosted copy")
c4,w4=leggauss(400)
def overlap(phi,h,R):
    r=np.linspace(1e-6,R,20001); d=r[1]-r[0]; f=phi(r); Z=np.sum(f**2*np.sinh(r)**2)*d
    # integrate over the partner radius r' : in H^3, average over angle = int phi(r') sinh r' dr' /(2 sinh r sinh h)
    F=np.concatenate([[0],np.cumsum((f*np.sinh(r))[1:]+(f*np.sinh(r))[:-1])*d/2])
    hi=np.interp(np.minimum(r+h,R),r,F); lo=np.interp(np.minimum(np.abs(r-h),R),r,F)
    return np.sum(f*np.sinh(r)**2*(hi-lo)/(2*np.sinh(r)*np.sinh(h)))*d/Z
for h in (0.5,1,2):
    print("   h=%.1f  bound h/sinh h=%.4f "%(h,h/np.sinh(h)),
      " ".join("R=%d: flat %.4f, best %.4f;"%(R,overlap(lambda r:np.ones_like(r),h,R),overlap(lambda r:np.sin(np.pi*r/R)/np.sinh(r),h,R)) for R in (3,10,30)))

print("4. All rules up to size k: link to everything in the future within rapidity k. Change under a boost of rapidity 1")
def ball_tv(k,h,n):
    if n==1: return h/(2*k)
    r=np.linspace(max(k-h,0),k,4001); d=r[1]-r[0]
    # logs avoid overflow; mass density sinh^(n-1), angle average of [moved outside k]
    lv=(n-1)*(np.log(np.sinh(r))-np.log(np.sinh(k)))
    cth=(np.cosh(r)*np.cosh(h)-np.cosh(k))/(np.sinh(r)*np.sinh(h)); cth=np.clip(cth,-1,1)
    out=(1+cth)/2 if n==3 else 1-np.arccos(cth)/np.pi
    rr=np.linspace(1e-9,k,200001); V=np.trapezoid(np.exp((n-1)*(np.log(np.sinh(rr))-np.log(np.sinh(k)))),rr)
    return np.trapezoid(np.exp(lv)*out,r)/V
for n,b in ((1,0),(2,2/np.pi*np.arcsin(np.tanh(.5))),(3,np.tanh(.5))):
    print("   %d+1:"%n," ".join("k=%d %.4f"%(k,ball_tv(k,1,n)) for k in (2,5,20,100)),"  limit bound %.4f"%b)
