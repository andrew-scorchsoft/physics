"""Referee 1 (gravity-33): re-derives the paper's constants from scratch, and tests a few side claims."""
import numpy as np
from math import pi, sqrt, log, cosh
from scipy.integrate import quad
rng = np.random.default_rng(1)
k = 1/(2*pi*sqrt(6))
c2 = 2*pi*sqrt(6)/3
retr = 2*6*pi**2*quad(lambda u:(u*u+(1-u)**2)**2,0,1)[0]
# loops with two below and two above, own parametrisation: 72 pi^3 * int 2 a^2 (1-a)^2 da
l22 = 72*pi**3*quad(lambda a:2*a*a*(1-a)**2,0,1)[0]
l121 = 36*pi**2*(4*pi/3)/20
tot = retr+l22+l121
print("second", c2, "upper", sqrt(c2)/2, sqrt(c2)/2*k)
print("retrace, 2+2, 1+2+1, total", retr, l22, l121, tot)
print("lower", c2**1.5/sqrt(tot)/2, c2**1.5/sqrt(tot)/2*k)
def ch(sig, big=False):
    a0=1/(16*pi**2*sig**4); ia=1/(64*pi**2*sig**4)
    return c2**1.5*a0**2/(2*sqrt(retr*ia+(0 if big else tot)*a0**2))
for s in (1,1.5,2,10):
    print("sigma",s,"c_h kappa /vacuum *sigma^4 =", ch(s)*k*16*pi**2*s**2*s**4)
# check of the retrace / loop constants by Monte Carlo on exactly null steps:
# number of common neighbours = 3 pi/rho * (range of t)
n=4*10**6
t0=rng.random(n); z0=rng.random(n)*2-1; rho=rng.random(n)*2
T1=t0+z0
ok=(T1>0)&(T1<1)
# common neighbour y at time ty: | |ty-t0| - |ty-T1| | <= rho <= |ty-t0|+|ty-T1|
def rng_len(m=400):
    ty=(np.arange(m)+.5)/m
    out=np.zeros(3)
    for i in range(0,200000):
        if not ok[i]: continue
        d0=ty-t0[i]; d1=ty-T1[i]
        g=(np.abs(np.abs(d0)-np.abs(d1))<=rho[i])&(np.abs(d0)+np.abs(d1)>=rho[i])
        up=(g&(d0>0)&(d1>0)).mean(); dn=(g&(d0<0)&(d1<0)).mean(); mid=(g&(d0*d1<0)).mean()
        w=4*pi*rho[i]**2*(3*pi/rho[i])**2*4
        # start corner x and opposite corner x+z: both below, both above, or one lowest and one highest
        out+=w*np.array([up*up+dn*dn, mid*mid, 2*up*dn])
    return out/200000
print("Monte Carlo: 2+2 =",rng_len(), "(second entry: starts at top or bottom, half of 1+2+1; third: start at a middle corner, other half)")
# de Sitter: interval volume, past links
V=lambda Z:(4*pi/3)*(log((Z+1)/2)-(Z-1)/(Z+1))
print("V near 1:",V(1.001)/(pi/6*1e-6)," V-(4pi/3)lnZ:",V(1e4)-4*pi/3*log(1e4),V(1e7)-4*pi/3*log(1e7))
for r in (.1,1,10,100):
    f=lambda x:(lambda Z:4*pi*r*np.exp(-r*V(Z))*Z*(quad(lambda g:sqrt(max(0,1+g*g-2*g*Z)),0,Z-sqrt(Z*Z-1))[0]))(np.exp(x))
    b=lambda x:4*pi*r*np.exp(-r*V(np.exp(x)))
    print("rho",r,"past links",quad(f,1e-9,60,limit=300)[0],"bound",quad(b,1e-9,60,limit=300)[0])
print("kappa sqrt(3/2)*4pi =",k*sqrt(1.5)*4*pi)
for m in (5,50,500):
    s=np.linalg.svd(np.triu(np.ones((m,m))),compute_uv=False).sum()/(2*m)
    print("half graph n",m,"average",s,"claimed at least",log(2*m+1)/(2*pi))
# links in the square lattice of 1+1 dimensions, three readings
R=12; P=[(t,x) for t in range(0,R+1) for x in range(-R,R+1)]
caus=lambda p:p!=(0,0) and p[0]>=abs(p[1]); chron=lambda p:p[0]>abs(p[1])
def links(rel,bet):
    return [p for p in P if rel(p) and not any(bet(m) and bet((p[0]-m[0],p[1]-m[1])) for m in P if m!=(0,0) and m!=p)]
print("null pairs count as related:",len(links(caus,caus)),"; timelike pairs, 'between' causal:",len(links(chron,caus)),
      "; timelike pairs, 'between' timelike, up to t=%d:"%R,len(links(chron,chron)))
