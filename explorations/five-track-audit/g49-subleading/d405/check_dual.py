#!/usr/bin/env python3
"""Finite scale source test and all-charge crossover; scalar leading M5 graph only."""
import math
from functools import lru_cache
import numpy as np
import sympy as s
from scipy.special import kve
from numpy.polynomial.legendre import leggauss

# Exact p8 band source algebra in the independent P,R,J module.
D,p,r,j,f,g=s.symbols('D P R J f g')
# f=F', g=VF''; D commutes with the radial coefficients at fixed A.
a=(7*f+g)/12; b=(-3*f+3*g)/12
assert s.simplify(a*(-3*(D-12)*j)+b*(3*D*j)-((g-5*f)*D*j/2+3*(7*f+g)*j))==0
Y,beta,ak=s.symbols('y beta a',positive=True)
# Radial weak identity: integration by parts turns all compact tests into one
# distributional density. D_V=V d/dV at fixed area, y.
v=s.symbols('V',positive=True); H=s.Function('H')(v)
DV=lambda h:v*s.diff(h,v)
assert s.simplify((s.diff(H/v,v,2)+5*s.diff(H/v**2,v))*v**3-(DV(DV(H))+2*DV(H)-8*H))==0
assert s.simplify((s.diff(H/v,v,2)-7*s.diff(H/v**2,v))*v**3-(DV(DV(H))-10*DV(H)+16*H))==0
assert s.expand((D+4)*(D-2))==D**2+2*D-8
assert s.expand((D-2)*(D-8))==D**2-10*D+16
# Weak-coupling and ordered-limit consistency of the local source.
# Axis J ~ t^-1 sqrt(y), Δ supplies -a*y; radial polynomial (-1+4)(-1-2)=-9.
assert (3)*(-3)==-9
# Ordered J -> 4 sigma e^-a, ΔJ=0; Π on 16 sigma e^-a is 384 sigma e^-a.
assert 6*(-2)*(-8)*4==24*16==384
# Strip the instanton exponential after applying Δ. For f=y exp(-beta*y),
# Δ=e^-beta*y L(y), L=y²(d²_y-2beta d_y+beta²-a²).
L=lambda U:s.expand(Y**2*(s.diff(U,Y,2)-2*beta*s.diff(U,Y)+(beta**2-ak**2)*U))
expr=s.factor((L(L(Y))-14*L(Y)+24*Y))
print('modal polynomial',expr)
poly=s.lambdify((Y,beta,ak),expr,'numpy')


def divs(k):return [b for b in range(1,k+1) if k%b==0]

# Direct theta lattice on the c-largest half cell, sum ALL labels below action cutoff.
def full_shape(t,y,k,npts=48,cut=40):
    emax=2*k+cut/(math.pi*y); a0=2*math.pi*k
    hi=emax*max(t,1/t)
    nodes,weights=leggauss(npts)
    fac=0.; out=np.zeros(2)
    def kernel(x,z):
        yy=z; E=[]
        for n2 in range(int(math.sqrt(emax/t/yy))+1):
            if n2==0:
                for n1 in divs(k):
                    w1=k//n1
                    # all neutral w2 with finite action
                    d2=emax*t*yy
                    w2=np.arange(math.ceil(x*w1-math.sqrt(d2)),math.floor(x*w1+math.sqrt(d2))+1)
                    E.extend((t*n1*n1/yy+(yy*w1*w1+(w2-x*w1)**2/yy)/t).tolist())
            else:
                dx=math.sqrt(emax*yy/t)
                for n1 in range(math.ceil(-x*n2-dx),math.floor(-x*n2+dx)+1):
                    mw=int(math.sqrt(emax*t/yy))
                    w1=np.arange(-mw,mw+1); rem=k-n1*w1; good=rem%n2==0
                    w1=w1[good];w2=rem[good]//n2
                    E.extend((t*((n1+x*n2)**2/yy+yy*n2*n2)+(yy*w1*w1+(w2-x*w1)**2/yy)/t).tolist())
        E=np.array(E); E=E[E<=emax]
        b0=np.pi*E
        # simultaneous sign of n,w, plus projector prefactor 1/t; polynomial retains y
        num=(2/t)*np.sum(poly(y,b0,a0)*np.exp(-(b0-a0)*y))
        aa,bb,cc=(1-x)/yy,(x*x+yy*yy-x)/yy,x/yy
        return num/yy**2*np.array((aa+bb+cc,aa*bb*cc))
    for x0,wx in zip(nodes,weights):
        x=(x0+1)/4; lo=math.sqrt(1-x*x)
        splits=sorted(set([lo,hi]+[z for z in (1,1.3,1.8,2.5,3.5,5.,8.,12.,18.,28.) if lo<z<hi]))
        for l,h in zip(splits[:-1],splits[1:]):
            for nj,wj in zip(nodes,weights):
                z=l+(nj+1)*(h-l)/2
                out+=wx/4*wj*(h-l)/2*kernel(x,z)
    return 6*out

# Independent Bessel-source lattice sum; finite action domain is certified for cutoff.
def edge_source(t,y,k,cut=50):
    smax=k+cut/(2*math.pi*y); low=min(t,1/t)
    maxLM=smax*smax/low
    nn=int(math.ceil(math.sqrt(maxLM/t))); ww=int(math.ceil(math.sqrt(maxLM*t)))
    p=[]
    for n1 in range(-nn,nn+1):
        for n2 in range(-nn,nn+1):
            if n2:
                for w1 in range(-ww,ww+1):
                    rem=k-n1*w1
                    if rem%n2:continue
                    w2=rem//n2
                    if abs(w2)>ww:continue
                    rho=math.sqrt((t*n2*n2+w1*w1/t)*(t*n1*n1+w2*w2/t))
                    if rho<=smax:p.append(rho)
            elif n1 and k%n1==0:
                w1=k//n1
                for w2 in range(-ww,ww+1):
                    rho=math.sqrt(w1*w1/t*(t*n1*n1+w2*w2/t))
                    if rho<=smax:p.append(rho)
    rho=np.array(p); B=2*np.pi*rho; a0=2*np.pi*k
    K0=kve(0,B*y)*np.exp(-(B-a0)*y); K1=kve(1,B*y)*np.exp(-(B-a0)*y)
    J=2*y/t*K0.sum()
    DJ=2/t*np.sum(-B*y*y*K1+(B*B-a0*a0)*y**3*K0)
    return J,DJ

for t,y,k in ((.83,1.05,1),(1.37,1.1,2)):
    J,DJ=edge_source(t,y,k)
    expected=np.array((-3*(DJ-12*J),3*DJ))
    result=full_shape(t,y,k,npts=44,cut=40)
    improved=full_shape(t,y,k,npts=56,cut=46)
    # Numerical cancellation can make R particularly hard, refine independently.
    err=np.max(np.abs(improved-expected)/np.maximum(1,np.abs(expected)))
    err2=np.max(np.abs(result-improved)/np.maximum(1,np.abs(improved)))
    print('full shape ΠP,ΠR vs independent J source',t,y,k,result,improved,expected,'scaled errors',err,err2)
    assert err<3e-5 and err2<3e-5

# All-charge axis J sum and independent one-dimensional Poisson transform.
def direct_axis(t,y,k,N=1500):
    a0=2*math.pi*k*y; j=np.arange(-N,N+1)
    return 8*y/t*sum(np.sum(kve(0,2*np.pi*y*np.sqrt(k*k+(b*j/t)**2))*np.exp(-2*np.pi*y*(np.sqrt(k*k+(b*j/t)**2)-k))) for b in divs(k))
def poisson_axis(t,y,k,N=1500):
    m=np.arange(-N,N+1); a0=2*np.pi*k*y
    return sum(4/b*np.sum(np.exp(-2*np.pi*k*(np.sqrt(y*y+(t*m/b)**2)-y))/np.sqrt(1+(t*m/(b*y))**2)) for b in divs(k))
for k in (1,2,6):
    for t,y in ((.73,.9),(2.1,4.3),(25,1.2),(140,800)):
        a0=direct_axis(t,y,k);b0=poisson_axis(t,y,k)
        assert abs(a0/b0-1)<1e-10,(a0,b0)
    for lam in (.5,1.,2.):
        y=10000.;t=lam*math.sqrt(y);j=np.arange(-80,81)
        lim=4/(lam*math.sqrt(k))*sum(np.exp(-np.pi*b*b*j*j/(k*lam*lam)).sum() for b in divs(k))
        got=direct_axis(t,y,k)
        assert abs(got/lim-1)<1e-4,(k,lam,got,lim)
        print('axis joint scale',k,lam,got,lim,'ordered continuum',4*sum(1/b for b in divs(k)))
print('PASS: exact leading-graph source and all-charge reciprocal crossover')
