"""Referee 3. (1) Long-distance mean of the Theorem 3(a) state against Bunch-Davies, D=4, two points at eta=-1, comoving distance r.
Mean shared past links by integral, treating the two links as independent (true to leading order; exact joint chance is a bit larger).
(2) Past links of a point in a radiation-dominated universe a=eta, from webs, against (2 pi sqrt(6 rho)) t^2/5."""
import numpy as np
from math import pi,sqrt
from patch_count import table,integral
rng=np.random.default_rng(3)
def shared(r,rho,V):
    # u_i=s-r_i; d^3z=2 pi r1 r2 dr1 dr2/r; need |r1-r2|<r<r1+r2
    x=np.linspace(-14,np.log(1e5),700); u=np.exp(x); h=x[1]-x[0]; tot=0
    for y in np.linspace(np.log(r/2*1.0000001),np.log(r*3000),500):   # s
        s=np.exp(y); r1=s-u; ok=r1>0; P=np.where(ok,np.exp(-rho*V(1+u*(2*s-u)/(2*(1+s)))),0); f=P*np.where(ok,r1,0)*u*h
        A=(np.abs(r1[:,None]-r1[None])<r)&(r1[:,None]+r1[None]>r); tot+=(1+s)**-4*s*(f@A@f)*2*pi/r
    return rho*tot*(np.log(r*3000)-np.log(r/2))/499
V=table(4)
print("(1) rho | r | shared past links | mean Re W, a=sqrt(m)/2 | Bunch-Davies 1/(4 pi^2 r^2) | ratio | large-density formula (pi rho/4a) r/(r+2)")
for rho in (9,1000):
    k2=rho/(24*pi**2); a=sqrt(k2*integral(4,rho,V))/2
    for r in (.5,1,3,10,30,100):
        n=shared(r,rho,V); w=k2*n/(4*a); bd=1/(4*pi**2*r*r); print(f"  {rho} | {r} | {n:.4g} | {w:.4g} | {bd:.4g} | {w/bd:.3f} | {pi*rho/(4*a)*r/(r+2):.3f}",flush=True)
print("(2) radiation: rho t^4 | past points | past links | formula")
for q in (10,100,1000,10000):
    rho=q; eta=sqrt(2.); mean=rho*4*pi/3*eta**8/280; c=[]          # t=eta^2/2=1
    g=np.linspace(0,eta,20001); f=g**4*(eta-g)**3; cu=np.concatenate([[0],np.cumsum((f[1:]+f[:-1])/2*np.diff(g))])
    for _ in range(60 if q<5000 else 15):
        n=rng.poisson(mean); e=np.sort(np.interp(rng.random(n)*cu[-1],cu,g))[::-1]; d=rng.normal(size=(n,3)); d/=np.linalg.norm(d,axis=1)[:,None]; p=d*((eta-e)*rng.random(n)**(1/3))[:,None]
        c.append(sum(not np.any((e[:i]-e[i])**2>((p[:i]-p[i])**2).sum(1)) for i in range(n)))
    print(f"  {q} | {mean:.1f} | {np.mean(c):.2f} +- {np.std(c)/sqrt(len(c)):.2f} | {2*pi*sqrt(6*rho)/5:.2f}",flush=True)
