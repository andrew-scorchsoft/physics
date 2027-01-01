"""Exact and independent numerical checks of the ordered large-determinant limit.
The physical p8 kernel/UV matching is not supplied by this calculation.
"""
import math
from itertools import product
import numpy as np
import sympy as sp
from scipy.special import kve
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss

# Exact saddle completion of the square for arbitrary rank (checked at rank 3).
S = sp.Matrix([[3,1,0],[1,4,1],[0,1,2]])
n, w = sp.Matrix([1,-1,0]), sp.Matrix([3,2,1])
alpha = sp.Rational(7,5)
k = (n.T*w)[0]
assert k == 1
v = alpha*S*n-w
E = alpha*(n.T*S*n)[0] + (w.T*S.inv()*w)[0]/alpha
assert E == 2*k + (v.T*S.inv()*v)[0]/alpha
X,Y=sp.symbols("X Y", real=True)
u,c,d=(1-X)/Y, Y+(X*X-X)/Y, X/Y
q=sp.expand(u*u+c*c+d*d)
assert sp.simplify(sp.integrate(q,(X,0,1)) - (Y**2-sp.Rational(1,3)+sp.Rational(7,10)/Y**2)) == 0

# Charged ODE checks the three Laurent terms of the large-t cusp formula.
a,y,t=sp.symbols("a y t",positive=True)
def operator(F): # (Delta_tau-6) after stripping exp(-a*y); a=2*pi*k
    return sp.expand(y*y*(sp.diff(F,y,2)-2*a*sp.diff(F,y))-6*F)
f=6*(t*(1+1/(a*y))-1/(3*t)+sp.Rational(7,10)/t**3*(1+3/(a*y)+3/(a*y)**2))
assert sp.simplify(operator(f)-(36/t-24*t*(1+1/(a*y)+1/t**2))) == 0

def divs(k): return [d for d in range(1,k+1) if k%d==0]
def sigma(k,r): return sum(d**r for d in divs(k))
def thscaled(s,k,y):
    return 2*math.sqrt(y/s)*sum(math.exp(-math.pi*y*(d*d*s+(k/d)**2/s-2*k)) for d in divs(k))
for k in (1,2,4,7):
    a0=2*math.pi*k*1.1
    for r in (-2,0,2,3):
        num=quad(lambda s: s**r*thscaled(s,k,1.1),0,np.inf,epsabs=1e-9)[0]
        exact=4*math.sqrt(1.1)*kve(r+.5,a0)*sum((k/d/d)**(r+.5) for d in divs(k))
        assert abs(num/exact-1)<5e-10,(k,r,num,exact)
# same direct integral checks the charge-divisor weights in q.
for k in (1,2,4):
    yy=1.2; a0=2*math.pi*k*yy; tt=4.1
    direct=3*quad(lambda s: thscaled(s,k,yy)*
                     (tt/s**2-1/(3*tt)+7*s**2/(10*tt**3)),0,np.inf,epsabs=1e-9)[0]
    exact=6*(tt*sigma(k,3)/k**2*(1+1/a0)-sigma(k,-1)/(3*tt)
                +7*sigma(k,5)/(10*tt**3*k**3)*(1+3/a0+3/a0*a0**-1))
    assert abs(direct/exact-1)<1e-9
print("PASS exact cusp moments at multiple charges and ODE")

# Independently compare lattice axis sum with the exact doubly Poisson kernel.
def axis_direct(tt,yy,N=800):
    a0=2*math.pi*yy; u=np.arange(-N,N+1)/tt
    s=np.sqrt(1+u*u)
    return 8*yy*np.sum((s+tt**-2/s)*kve(1,a0*s)*np.exp(-a0*(s-1)))
def axis_poisson(tt,yy,N=800):
    a0=2*math.pi*yy; m=np.arange(-N,N+1)
    r=np.sqrt(a0*a0+(2*math.pi*tt*m)**2)
    return 4*tt*np.sum(np.exp(-r+a0)*(a0*a0*(r+1)/r**3+tt**-2))
for tt,yy in [(0.7,.8),(1.2,2.5),(4,1.1),(25,1.1),(50,10),(12,100)]:
    b1,b2=axis_direct(tt,yy),axis_poisson(tt,yy)
    assert abs(b1/b2-1)<1e-11,(tt,yy,b1,b2)
    print("axis direct/dual",tt,yy,b1,b2)
for ratio in (0.4,1.,2.):
    yy=10000.; tt=ratio*math.sqrt(yy)
    asym=sum(math.exp(-math.pi*j*j/ratio**2) for j in range(-50,51))
    got=axis_direct(tt,yy)/(4*math.sqrt(yy))
    assert abs(got/asym-1)<.002
print("PASS double limit crossover and exact axis dual sum")

# Direct numerical full charged shape integral, not the cusp-expansion formula.
# Region c>=u,d has bottom Y=sqrt(1-X^2), X∈[0,.5] on its left half.
# Three edge permutations and X reflection multiply it by six.
def theta_full_scaled(tt,xx,Y,yy):
    # n2=0, n1=w1=±1: Poisson only w2, with all modes.
    v=math.pi*tt*Y/yy
    lmax=int(math.ceil(math.sqrt(45/v)))
    ell=np.arange(1,lmax+1)
    fac=1+2*np.sum(np.exp(-v*ell*ell)*np.cos(2*math.pi*xx*ell))
    total=2*math.sqrt(yy*Y/tt)*math.exp(-math.pi*yy*(tt/Y+Y/tt-2))*fac
    # n2>0 and sign simultaneous. For every n and w1 the charge fixes w2.
    emax=2+48/(math.pi*yy)
    n2max=int(math.sqrt(emax/(tt*Y)))
    w1max=int(math.sqrt(emax*tt/Y))
    for n2 in range(1,n2max+1):
        dx=math.sqrt(emax*Y/tt)
        for n1 in range(math.ceil(-xx*n2-dx),math.floor(-xx*n2+dx)+1):
            for w1 in range(-w1max,w1max+1):
                rem=1-n1*w1
                if rem%n2: continue
                w2=rem//n2
                E=tt*((n1+xx*n2)**2/Y+Y*n2*n2)+(Y*w1*w1+(w2-xx*w1)**2/Y)/tt
                if E<=emax: total+=2*math.exp(-math.pi*yy*(E-2))
    return total
def full_shape(tt,yy,npts=64):
    nodes,weights=leggauss(npts)
    out=0.
    for nx,xw in zip(nodes,weights):
        xx=(nx+1)/4
        lo=math.sqrt(1-xx*xx)/tt
        splits=sorted(set([lo]+[z for z in (.12,.25,.5,1,2,4,8,16,26) if z>lo]))
        val=0.
        for l,h in zip(splits,splits[1:]):
            for nz,zw in zip(nodes,weights):
                z=(nz+1)*(h-l)/2+l; Y=tt*z
                u,c,d=(1-xx)/Y,Y+(xx*xx-xx)/Y,xx/Y
                val+=zw*(h-l)/2*tt*(u*u+c*c+d*d)/Y**2*theta_full_scaled(tt,xx,Y,yy)
        out+=xw/4*val
    return 6*out
def large_t(tt,yy):
    a0=2*math.pi*yy
    return 6*(tt*(1+1/a0)-1/(3*tt)+7/(10*tt**3)*(1+3/a0+3/a0**2))
for yy in (.9,1.3):
    errors=[]
    for tt in (2,4,8,16):
        got=full_shape(tt,yy,36); expect=large_t(tt,yy)
        err=abs(got/expect-1)
        errors.append(err)
        print("full shape vs cusp formula",tt,yy,got,expect,"relative error",err)
        if tt>=8:
            assert abs(full_shape(tt,yy,48)/got-1)<1e-9
            assert err<2e-6
    assert errors[1]<errors[0] and errors[2]<errors[1]
print("PASS full charged shape numerical test; no physical matching assumed")
