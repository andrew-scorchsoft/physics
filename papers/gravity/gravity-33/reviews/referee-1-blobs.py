"""Referee 1 (gravity-33): (a) links shared by two blobs a time t apart on the light cone; (b) the '0.015 T' of Table 3's caption, for a slab and for a diamond."""
import numpy as np
from math import pi, sqrt
rng=np.random.default_rng(2)
def ball(n,s):
    x=rng.normal(size=(n,4)); x/=np.linalg.norm(x,axis=1)[:,None]; return x*s*rng.random(n)[:,None]**.25
print("(a) mean links between balls of radius s, centres (0,0) and (t,t): times t/s^7 should be constant")
for s in (1.5,2,3):
    for t in (s**3,s**5,s**7):
        n=2*10**7; a,b=ball(n,s),ball(n,s)
        dt=t+b[:,0]-a[:,0]; dx=t+b[:,1]-a[:,1]; p=b[:,2:]-a[:,2:]
        q=(dt-dx)*(dt+dx)-(p**2).sum(1); m=(np.exp(-pi/24*q*q)*(q>0)).mean()*(pi*pi/2*s**4)**2
        print(f"  s={s} t={t:.1f}  links={m:.3g}  links*t/s^7={m*t/s**7:.3g}")
# (b) leading-order mean links per point: sqrt(6)/2 * (sum over future and past) int dOmega L^2/2, L = length in time of the null ray inside the region
n=4*10**6
p=rng.random((n,4))-.5; p=p[np.abs(p[:,0])+np.linalg.norm(p[:,1:],axis=1)<.5]       # diamond of duration 1
k=rng.normal(size=(len(p),3)); k/=np.linalg.norm(k,axis=1)[:,None]
def L(t,x):   # largest l with t+l+|x+l k| <= 1/2 ; |x+lk|^2=(h-l)^2, h=1/2-t
    h=.5-t; return (h*h-(x**2).sum(1))/(2*(h+(x*k).sum(1)))
dg=sqrt(6)/2*4*pi*.5*((L(p[:,0],p[:,1:])**2).mean()+(L(-p[:,0],p[:,1:])**2).mean())
print("(b) links per point / T^2, large T: slab",2*pi*sqrt(6)/3," diamond",dg)
print("    prediction scales as root mean square: slab 0.015 T, diamond about",0.01497*sqrt(dg/(2*pi*sqrt(6)/3)),"T  (Table 3: 0.045/11.12, 0.069/15.72, 0.103/22.24 =",.045/11.12,.0693/15.72,.1034/22.24,")")
