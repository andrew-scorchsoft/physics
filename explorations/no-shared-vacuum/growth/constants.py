"""Independent check of the limits used in PROOF.md, by random sampling of link loops in the slab 0<t<T (all of space).
Links are given weight exp(-V), V = volume between, and distinct links are treated as independent (the T->infinity limit).
Prints sum-of-squares/N/T^2 and the two kinds of true 4-loop /N/T^4, against pi*sqrt6*2/3, 4.8 pi^3, 2.4 pi^3."""
import numpy as np
from math import pi
c=pi/24; S1=6**.5; rng=np.random.default_rng(5)
def link(n,T):                                       # random link vector, uniform t in (0,T); returns vector and weight 1/density
    t=rng.uniform(0,T,n); s=abs(rng.normal(0,1/np.sqrt(2*c),n))   # density of s: exp(-c s^2)/S1
    r2=t*t-s; ok=r2>0; r=np.sqrt(np.where(ok,r2,0)); mu=rng.uniform(-1,1,n); ph=rng.uniform(0,2*pi,n); q=np.sqrt(1-mu*mu)
    v=np.c_[t,r*q*np.cos(ph),r*q*np.sin(ph),r*mu]
    return v,np.where(ok,T*S1*4*pi*r/2,0.)           # d^4y = ds r^2 dr dOmega/(2t) -> ds dt r/2 dOmega at fixed s
def k(v):
    s=v[:,0]**2-(v[:,1:]**2).sum(1); return np.where((v[:,0]>0)&(s>0),np.exp(-c*np.maximum(s,0)**2),0)
for T in (10.,20.,40.,80.):
    n=2_000_000; B=60; d=[];A=[];P=[]
    for b in range(B):
        t0=rng.uniform(0,T,n)
        w,gw=link(n,T); u,gu=link(n,T); v,gv=link(n,T)
        iny=t0+w[:,0]<T
        d.append(2*(gw*iny).mean())
        # lower x,x', upper y,y': y=x+w, x'=y-u, y'=x'+v, need y'-x linked... closed by x->y'
        tx=t0+w[:,0]-u[:,0]; ty=tx+v[:,0]
        A.append(2*(gw*gu*gv*iny*(tx>0)*(ty<T)*k(w-u+v)).mean())
        # path type: x<y<z, x<y'<z: y=x+w, z=y+u, y'=x+v, need z-y' linked
        tz=t0+w[:,0]+u[:,0]
        P.append(4*(gw*gu*gv*(tz<T)*k(w+u-v)).mean())
    f=lambda a,p:f"{np.mean(a)/T**p:8.2f}+-{np.std(a)/B**.5/T**p:.2f}"
    print(f"T={T:4.0f} squares {f(d,2)} (5.13)  two-below-two-above {f(A,4)} (148.8)  up-and-down paths {f(P,4)} (74.4)",flush=True)
