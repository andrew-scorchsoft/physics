"""Finite torus scalar/tadpole identities; no tensor six-point dynamics inferred."""
from math import pi, sqrt, gcd
from fractions import Fraction
import numpy as np
from scipy.special import erf, zeta, kv, gamma
from scipy.integrate import quad
import sympy as sp

def latt(N=24):
    a=np.arange(-N,N+1)
    return np.array(np.meshgrid(a,a,indexing='ij')).reshape(2,-1).T

def vectors(v,y,x,N=24):
    r=latt(N); m,n=r.T
    Q=2*pi/sqrt(v*y)*np.stack([m-x*n,-y*n],1)
    W=sqrt(v/y)*np.stack([y*m,-n-x*m],1)
    return r,Q,W

def epstein(s,y,x):
    out=2*zeta(2*s,1)*y**s+2*sqrt(pi)*gamma(s-.5)/gamma(s)*zeta(2*s-1,1)*y**(1-s)
    for k in range(1,60):
        sig=sum(d**(1-2*s) for d in range(1,k+1) if k%d==0)
        c=4*pi**s/gamma(s)*sig*k**(s-.5)*sqrt(y)*kv(s-.5,2*pi*k*y)
        out+=2*c*np.cos(2*pi*k*x)
    return out

# Full shifted tadpole: integer q shift invariant, and q dot product shifts as expected.
v,y,x=1.27,.82,.31
r,Q,W=vectors(v,y,x)
q=np.array([2,1])
P=2*pi/sqrt(v*y)*np.array([q[0]-x*q[1],-y*q[1]])
M2=P@P
Q2=np.sum(Q*Q,axis=1)
qp=Q@P
W2=np.sum(W*W,axis=1); nonzero=(W2>0)
W2=W2[nonzero]; W=W[nonzero]; rw=r[nonzero]
pW=W@P
assert np.max(abs(pW-2*pi*(rw@q)))<1e-10
W0=sqrt(v/y)*np.array([y, -x])
test_cut=v/(4*pi)
for t in [.03,.12,.5]:
    Z=np.exp(-t*Q2).sum()
    U=Q+P
    UE=np.exp(-t*np.sum(U*U,axis=1))
    assert abs(UE.sum()-Z)<1e-11
    assert abs((qp*UE).sum()+M2*Z)<1e-9

# Tadpole traces: E(s) independent Fourier evaluation vs original heat trace integral,
# with small-t dual nonzero winding evaluation for stable cancellation.
def tr_integrand(u,j):
    t=np.exp(u)
    if t<test_cut:
        A=W2/4
        terms=[np.ones_like(A), 1/t-A/t**2,2/t**2-4*A/t**3+A*A/t**4]
        s=v/(4*pi*t)*np.sum(terms[j]*np.exp(-A/t))
    else:
        s=np.sum(Q2**j*np.exp(-t*Q2))-gamma(j+1)*v/(4*pi*t**(j+1))
    return s/t/(16*pi*pi)

for j,fac in [(0,1/4),(1,-4),(2,144)]:
    val=quad(lambda u:tr_integrand(u,j),-25,25,points=[np.log(test_cut)],epsabs=2e-10,epsrel=2e-11)[0]
    want=fac*epstein(j+2,y,x)/(pi**3*v**(j+1))
    assert abs(val-want)<max(2e-10,1e-10*abs(want)), (j,val,want)
    print("tadpole trace",j,val,want)

# Null contraction J_2 and J_4: original heat plus analytically continued noncompact Gaussian.
# Independent sum over nonzero winding moment formula.
for rank in [2,4]:
    def integrate(u):
        t=np.exp(u)
        if t<test_cut:
            factor=(-1 if rank==2 else 1)*(pW/(2*t))**rank
            total=v/(4*pi*t)*np.sum(factor*np.exp(-W2/(4*t)))
        else:
            if rank==2: f=qp**2-M2/(2*t)
            else: f=qp**4-3*M2/t*qp**2+3*M2*M2/(4*t*t)
            total=np.sum(f*np.exp(-t*Q2))
        return total/t/(16*pi*pi)
    val=quad(integrate,-25,25,points=[np.log(test_cut)],epsabs=2e-9,epsrel=2e-11)[0]
    _,_,WL=vectors(v,y,x,200)
    WL=WL[np.sum(WL*WL,axis=1)>0]
    WSL=np.sum(WL*WL,axis=1)
    pref=(-6 if rank==2 else 480)*v/pi**3
    # rank=2 denominator W^8=(W²)^4, rank4 W^12=(W²)^6
    predicted=pref*np.sum((WL@P)**rank/WSL**(rank+2))
    assert abs(val-predicted)<max(2e-6,1e-8*abs(val)), (rank,val,predicted)
    print("null contraction",rank,val,predicted)

# At six-null transfer, integrate Feynman shift analytically across x before
# doing proper-time integration. Original heat at moderate/large T, projected
# dual heat at small T. Compare closed rank-one winding sum.
def mixed_zero(q):
    q=np.array(q,dtype=float)
    p=2*pi/sqrt(v*y)*np.array([q[0]-x*q[1],-y*q[1]])
    m2=p@p
    div=gcd(int(q[0]),int(q[1]))
    c=Q@p/m2
    R=np.maximum(Q2-m2*c*c,0)
    mask=rw@q==0
    WW=W2[mask]
    def f(u):
        t=np.exp(u)
        if t<test_cut:
            Z=v/(4*pi*t)*np.exp(-WW/(4*t)).sum()
        else:
            z=sqrt(t*m2)
            term=sqrt(pi)/(2*z)*(erf(z*(1+c))-erf(z*c))*np.exp(-t*R)
            Z=term.sum()-v/(4*pi*t)
        return Z
    upper=18
    numeric=quad(f,-25,upper,points=[np.log(test_cut)],epsabs=1e-10,epsrel=2e-10)[0]
    tmax=np.exp(upper)
    numeric+=2*div*sqrt(pi/(m2*tmax))-v/(4*pi*tmax)
    analytic=pi*y*div**2/(3*abs(q[0]-(x+1j*y)*q[1])**2)
    assert abs(numeric-analytic)<1e-7, (q,numeric,analytic)
    print("mixed bubble q",q,"I",numeric,analytic)

for q0 in [(1,0),(2,1),(4,2),(0,3),(-1,1)]:
    mixed_zero(q0)

# Nonanalytic threshold at nonprimitive q: root terms evaluated by integration
# of log((A(x-x0)^2+delta x(1-x))/(A(x-x0)^2)).
q=np.array([4,2]); div=gcd(*q); p=2*pi/sqrt(v*y)*np.array([q[0]-x*q[1],-y*q[1]]);A=p@p
for delta in [1e-4,1e-6,1e-8]:
    got=0.
    for j in range(1,div):
        z=j/div
        # Raw x-space adaptive quadrature missed the shrinking peak at delta=1e-8;
        # use x=z+ell*tan(theta), retaining exact transformed bounds.
        ell=sqrt(delta/A)
        lo=np.arctan(-z/ell);hi=np.arctan((1-z)/ell)
        def fun(theta):
            U=np.tan(theta)
            X=z+ell*U
            if U==0: return 0.
            return ell*(1+U*U)*np.log1p(max(0.,X*(1-X))/(U*U))
        got-=quad(fun,lo,hi,points=[0.],epsabs=1e-11,epsrel=1e-9,limit=400)[0]
    target=-2*pi*sqrt(delta/A)*sum(sqrt(j/div*(1-j/div)) for j in range(1,div))
    assert abs(got/target-1)<2e-3, (delta,got,target)
    print("interior threshold",delta,got,target)
# Endpoint only: exact integral for denominator x² A+delta x(1-x)
for dA in [1e-4,1e-6]:
    # log([x+(1-x)*dA]/x), integral exactly -dA log(dA)/(1-dA)
    got=quad(lambda z:np.log1p(dA*(1-z)/z),0,1,epsabs=1e-12)[0]
    assert abs(got+dA*np.log(dA)/(1-dA))<1e-10

# Collapse identity before the loop sum. Symmetric dot is (D2-D1)/2.
D1,D2=sp.symbols("D1 D2",nonzero=True)
assert sp.cancel((D2-D1)**2/(D1*D2)-(D1/D2+D2/D1-2))==0

# Complete Poisson master tensor factors exactly from Gaussian characteristic function.
h=sp.symbols('h')
t,w=sp.symbols("t w",positive=True)
G=sp.exp(h**2/(4*t)+sp.I*h*w/(2*t))
assert sp.simplify(sp.diff(G,h,2).subs(h,0)-(1/(2*t)-w*w/(4*t*t)))==0
assert sp.simplify(sp.diff(G,h,4).subs(h,0)-(3/(4*t*t)-3*w*w/(4*t**3)+w**4/(16*t**4)))==0

print("All scalar/tadpole finite-torus checks pass.")
