#!/usr/bin/env python3
"""Independent uniformity diagnostics for D394. No physical E asserted.

Uses Jacobi series for the R wall in D390 MU-SEAM, a direct quadrature
in t=1/sin u and exact retained/heavy heat-kernel integrals. Neither
imports the earlier code nor fits a coefficient.
"""
import math
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import gamma
import sympy as sp

PI=math.pi

# theta functions with the common e^(-X/8) factored from theta_1,2.
# w is real here. The series is in z=exp(-X/2).
def tr(k,w,X):
    if k in (3,4):
        return 1+2*sum((-1 if k==4 else 1)**j *
                       math.exp(-X*j*j/2)*math.cos(j*w)
                       for j in range(1,12))
    f = math.cos if k==2 else math.sin
    return 2*sum((-1 if k==1 else 1)**j *
                 math.exp(-X*j*(j+1)/2)*f((j+.5)*w)
                 for j in range(12))

def t1prime(X):
    return sum((-1)**j*(2*j+1)*math.exp(-X*j*(j+1)/2)
               for j in range(12))

def theta12_reduced(k,w,X,f):
    # w is the real part of p +/- u. Factored common n=-1/2 term.
    # For p+i fX, relative exponent for n=-1/2+m is
    # -X[(m*m-m)/2 + m*f]; always <= 0 when 0<f<1.
    return sum(((-1)**m if k==1 else 1) *
               np.exp(-X*((m*m-m)/2+m*f)+1j*m*w)
               for m in range(-9,10))

def ratio(u,X,f,p=.3):
    def R(P):
        return (theta12_reduced(2,P-u,X,f)*theta12_reduced(1,P+u,X,f) /
                (theta12_reduced(2,P+u,X,f)*theta12_reduced(1,P-u,X,f)))
    return ((R(p)+R(p+PI))/2).real

def stat(u,X,tD,tN,system='mixed'):
    # `eta_reduced` has the exp(-X/24) factored out.
    eta_reduced=math.prod(1-math.exp(-j*X) for j in range(1,36))
    E=tr(1,2*u,X)/t1prime(X)
    if system=='mixed':
        pref=tr(2,0,X)*tr(3,0,X)**2 /(eta_reduced**6*tr(4,0,X)**2)
        pair=tD*tr(2,2*u,X)+tN*tr(2,0,X)*tr(3,2*u,X)/tr(3,0,X)
    else:
        pref=tr(2,0,X)**3/eta_reduced**12
        pair=tD*tr(2,2*u,X)
    return 4*PI*pref*pair/E

def leading(u,tD,tN,system='mixed'):
    if system=='pure':
        return 32*PI*tD*math.cos(u)/math.sin(u)
    return 8*PI*(tD*math.cos(u)+tN)/math.sin(u)

def intrins1(u,tD,tN):
    return 8*PI*(8*(tD*math.cos(u)+tN)+
                  2*tN*(math.cos(2*u)-1))/math.sin(u)

# Check actual pointwise leading Jacobi term, including angular endpoints.
for u in [.013,.22,.8,1.45,2.6]:
    for tD in [.5,.75,1.]:
        tN=1-tD
        X=20.
        z=math.exp(-X/2)
        assert abs((stat(u,X,tD,tN)-leading(u,tD,tN))/z -
                   intrins1(u,tD,tN))<.003*(1+abs(intrins1(u,tD,tN)))
for f in [.25,.4,.5,.7]:
    for u in [.0005,.02,.9,2.9,PI-.0005]:
        X=14.
        r=math.exp(-X*min(f,1-f))
        assert abs(ratio(u,X,f)-1) <= 1300*math.sin(u)*r*r
print('pointwise intrinsic mixed gap 1/2 coefficient and averaged PCO endpoint bound: pass')

# Signed wall delta. Use t = 1/sin(u), then x=t/l; integral is difference
# between left and right halves. Normalisation 1/4pi (mixed) or 1/8pi
# (pure) matches D390 MU-SEAM's orientation/spin projection.
def delta(alpha,l,tD=.75,tN=.25,f=.5,system='mixed',j=0):
    norm=1/(4*PI) if system=='mixed' else 1/(8*PI)
    def fn(x):
        t=l*x
        u=math.asin(1/t)
        X=2*math.log(alpha*l/t)
        g1=stat(u,X,tD,tN,system)*ratio(u,X,f)-leading(u,tD,tN,system)
        v=PI-u
        g2=stat(v,X,tD,tN,system)*ratio(v,X,f)-leading(v,tD,tN,system)
        return norm*2*(g1-g2)/x*(-X)**j
    return quad(fn,1/l,1,epsabs=2e-7,epsrel=2e-7,limit=170)[0]

def first(alpha,l,tD=.75):
    return 32*tD/(alpha*l)*(l*math.sqrt(l*l-1)-math.acosh(l))

# Numerical nonuniformity check. Increasing l with alpha retains a finite
# correction; at fixed l it decays. This is an isolated regulated wall.
for l in [12.,64.]:
    for alpha in [80.,300.,1000.]:
        d=delta(alpha,l)
        f=first(alpha,l)
        print('fixed l=%g alpha=%g: actual wall delta %.7g, first level %.7g'%(l,alpha,d,f))
        assert abs(d/f-1)<.12
for alpha in [30.,80.,240.,800.]:
    d=delta(alpha,alpha)
    f=first(alpha,alpha)
    print('diagonal l=alpha=%g: actual wall delta %.7g, first level %.7g (limit 24)'%(alpha,d,f))
    assert abs(d/24-1)<.3
    if alpha>=240:
        assert abs(d/24-1)<.035
# Check one real h-derivative of the isolated delta grows log alpha along the diagonal.
for alpha in [100.,500.]:
    d=delta(alpha,alpha,j=1)
    print('h derivative at diagonal alpha=%g: %.6g, expected slope scale %.6g'%(alpha,d,-48*math.log(alpha)))
    assert abs(d/(-48*math.log(alpha))-1)<.25

# Explicit Fock coefficient generating majorant. It overcounts GSO-projected
# physical mixed transverse oscillator modes; 4 half and 4 integer bosons
# and their 8 fermions combine into 4 copies for each positive half-step.
# A coefficient count is not enough by itself to bound arbitrary vertices!
def character(k=4,M=55):
    c=np.zeros(M+1,dtype=object); c[0]=1
    for m in range(1,M+1):
        for _ in range(k):
            # each fermionic factor (1+z^m)
            f=c.copy(); f[m:]+=c[:-m]
            # each bosonic factor (1-z^m)^-1
            for j in range(m,M+1):
                f[j]+=f[j-m]
            c=f
    return c
c=character()
assert c[0]==1 and c[1]==8 and c[2]==40
# A Cauchy bound from four independent bosonic and four fermionic factors,
# analytic radius arbitrary r<1; here r=exp(-1/2).
r=math.exp(-.5)
logz=8*r/(1-r)**2
for k in range(1,len(c)):
    assert math.log(int(c[k])) <= logz-k*math.log(r)
print('mixed Fock oscillator count majorant: pass')

# Duhamel and ordered two-mark kernels and their integrated stub versions.
X,N,h,L=sp.symbols('X N h L',positive=True)
s,t=sp.symbols('s t',positive=True)
f1=(1-sp.exp(-N*X))/N
f2=X/N-(1-sp.exp(-N*X))/N**2
assert sp.simplify(sp.integrate(sp.exp(-N*s),(s,0,X))-f1)==0
assert sp.simplify(sp.integrate((X-s)*sp.exp(-N*s),(s,0,X))-f2)==0
i1=(sp.exp(-h*L)/h-sp.exp(-(h+N)*L)/(h+N))/N
i2=sp.exp(-h*L)*(L/h+1/h**2)/N-i1/N
assert sp.simplify(sp.diff(i1,L)+sp.exp(-h*L)*f1.subs(X,L))==0
assert sp.simplify(sp.diff(i2,L)+sp.exp(-h*L)*f2.subs(X,L))==0

# Pure conjugation transport: mixed source block need not decay. A finite
# projected model at actual mixed first gap N=1/2 gives exact secular
# cancellation only with the second gauge source / Schur seagull.
N0,h0,L0=.5,.037,3.2
H=np.diag([h0,h0+N0])
A=np.array([[0.,.73],[-.73,0.]])
B=np.array([[0.,-.22],[.22,0.]])
comm=lambda P,Q:P@Q-Q@P
V,W=comm(A,H),comm(B,H)
U=(comm(A,comm(B,H))+comm(B,comm(A,H)))/2
assert abs(U[0,0]-(V[0,1]*W[1,0]+W[0,1]*V[1,0])/N0)<1e-14
# the two uncorrected derivative pieces at a large length:
for X0 in [2.,10.,80.]:
    eps=1e-5
    def heat(a):
        K=expm(a*A)
        return expm(-X0*K@H@K.T)
    mat_der=(heat(eps)-heat(-eps))/(2*eps)
    f1_num=math.exp(-h0*X0)*(-math.expm1(-N0*X0))/N0
    assert abs(mat_der[0,1]+V[0,1]*f1_num)<1e-8
    if X0>=80:
        assert abs(mat_der[0,1])/math.exp(-X0*h0)>.7
print('retained-heavy marked transports and two-mark Schur seagull: pass')

# Joint a/stub bound for the four-photon retained n=2 distribution:
for p in [1.,2.,2.5]:
    moment=gamma(3-p)*gamma(3.5+p/2)/(2*gamma(3.5))
    for a in [1e-3,1e-6]:
        ell=(p+1)/(2*N0)*math.log(1/a)+2.
        assert abs(math.exp(-N0*ell)*a**(-(p+1)/2)*moment-math.exp(-1)*moment)<1e-10
print('joint weak-coupling / projected strip suppression threshold: pass')

# Sharper subexponential oscillator coefficient bound.
for m in range(1,len(c)):
    assert math.log(int(c[m])) <= 2*PI*math.sqrt(m)

# A complete mixed massive curved-window Stokes pair cancels *before* the
# oscillator or h limits. Independent analytic g_N and horizontal derivative;
# general levels may have no such single primitive until their chart closes.
for ls,alpha in [(7.,4.),(50.,30.)]:
    u0=math.asin(1/ls); L=2*math.log(alpha)
    for gap in [.5,1.,2.]:
        for h in [0.,.17]:
            g=lambda u:(.75*math.cos(u)+.25)/math.sin(u)
            # -g'(u)
            n=lambda u:(.75+.25*math.cos(u))/math.sin(u)**2
            Y=lambda u:2*math.log(alpha*ls*math.sin(u))
            lam=h+gap
            seam=quad(lambda u:g(u)*2/math.tan(u)*math.exp(-lam*Y(u)),
                      u0,PI-u0,epsabs=1e-10)[0]
            partner=quad(lambda u:n(u)*(math.exp(-lam*Y(u))
                                         -math.exp(-lam*L))/lam,
                         u0,PI-u0,epsabs=1e-10)[0]
            assert abs(seam+partner)<2e-9*(1+abs(seam))
# Exact bound on moments of regulator logs, after x -> 1/(l x).
for gap in [.5,1.,2.]:
    for j in range(3):
        alpha,l=30.,91.
        actual=quad(lambda v:v**(2*gap)*(2*math.log(alpha/v))**j,
                    1/l,1,epsabs=1e-10)[0]
        bound=2**j*sum(math.comb(j,m)*math.log(alpha)**(j-m)*math.factorial(m)/
                      (2*gap+1)**(m+1) for m in range(j+1))
        assert actual<=bound*(1+1e-10)
print('matched massive windows, subexponential level counts and h-jet bounds: pass')
