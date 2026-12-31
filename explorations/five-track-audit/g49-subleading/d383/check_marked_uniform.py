#!/usr/bin/env python3
"""D383 marked SWY tails and two background derivatives; not a physical E."""
import math
import itertools
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma, gammaincc, gammainc
import sympy as sp
import mpmath as mp

mp.mp.dps = 55


def close(a, b, tol=3e-9):
    assert abs(a-b) <= tol * max(abs(a), abs(b), 1e-14), (a,b)


# General positive monomial law: independent integrations in original h,r.
for n,p,s,e in [(2,0,0,.3),(2,1.,-2.,.1),(2,5.,0.,.2),
                (2,.5,-.5,.07),(0,1.,0.,.5)]:
    k=2*n+3
    kap=k+s-p
    assert kap>0
    formula=gamma(3+p)*gamma(kap/2)*e**(-kap)/2
    # integrate h analytically then r independently, and r through transformed
    # gamma law with direct numerical quadrature; compare both.
    value=gamma(3+p)*quad(lambda r:r**(kap-1)*math.exp(-(e*r)**2),
                            0,np.inf,epsabs=1e-10)[0]
    close(value,formula)
    # Independent h first after r fixed for two original-space sample slices.
    for rr in [.31,1.2]:
        original=quad(lambda h:h**(2+p)*rr**(2*n+5+s)*
                      math.exp(-h*rr-(e*rr)**2),0,np.inf)[0]
        permuted=gamma(3+p)*rr**(kap-1)*math.exp(-(e*rr)**2)
        close(original,permuted)

# Exact Grassmann count / weight identity, all allowed finite degrees at
# total weight <=14. Counts enumerate possible monomials, not actual tensor
# nonzero selection rules.
maxima={}
for b,d,l,m,j in itertools.product(range(15),range(15),range(9),range(9),range(5)):
    if l<m or (l-m)%2:
        continue
    W2=2*(b+d)+3*(l+m)+4*j   # twice W
    if W2>28:
        continue
    p4=2*d+l-m               # four times p
    s4=2*b-2*l-4*j           # four times s
    assert (p4-s4)==W2-4*(b+m)
    adverse=(p4-s4)/4
    for name,condition in (("weight8",W2<=16),
                           ("weight10",W2<=20),
                           ("weight14-relative",W2<=28 and b+m>=2)):
        if condition:
            maxima[name]=max(maxima.get(name,-100), adverse)
            assert 7-adverse >= (3 if name=="weight8" else 2)
assert maxima=={"weight8":4.0,"weight10":5.0,"weight14-relative":5.0},maxima
print("Marked saturation identity and worst tail powers:", maxima)

# Sharp-cut derivative estimates. Independent h and r scaling; rescale v=Rt
# to avoid missing the far-tail saddle numerically. Derivative limits are
# exact Gamma constants, with the finite-R inequalities checked directly.
for p,s in [(0.,0.),(1.,-2.),(5.,0.),(.5,-.5)]:
    az=3+p
    kap=7+s-p
    c=2/gamma(kap/2)
    pref=gamma(az+kap)/(gamma(az)*gamma(kap/2+1))
    smallpref=gamma((kap+az)/2)/(gamma(kap/2)*gamma(az+1))
    for R in [1.1,5.,80.,400.]:
        vals=[]
        for j in range(3):
            def ff(v):
                if j==0:
                    q=gammaincc(az,v)
                elif j==1:
                    q=-v**az*math.exp(-v)/gamma(az)
                else:
                    q=-(az-v)*v**az*math.exp(-v)/gamma(az)
                return c*v**(kap-1)*math.exp(-(v/R)**2)*q
            vals.append(quad(ff,0,100,epsabs=1e-11)[0])
        Pscaled,Dscaled,D2scaled=vals
        assert 0<Pscaled<=pref*(1+1e-10)
        # As R->infinity the three scaled tails approach Gamma pref,
        # -kap pref and kap² pref respectively.
        if R==400.:
            close(Pscaled,pref,3e-3)
            close(Dscaled,-kap*pref,4e-3)
            close(D2scaled,kap**2*pref,5e-3)
        # Small U bound independently by integrating T.
        delta=1/R
        small=quad(lambda t:c*t**(kap-1)*math.exp(-t*t)*
                   gammainc(az,delta*t),0,np.inf)[0]
        assert small <= smallpref*delta**az*(1+1e-7)
    # Compare derivative to centered difference under multiplicative R
    # change, integrating original T rather than the rescaled integrand.
    R=3.5
    def B(R):
        return quad(lambda t:c*t**(kap-1)*math.exp(-t*t)*
                    gammaincc(az,R*t),0,np.inf)[0]
    def Bd(j):
        if j==1:
            return quad(lambda t:-c*t**(kap-1)*math.exp(-t*t-R*t)*
                        (R*t)**az/gamma(az),0,np.inf)[0]
        return quad(lambda t:-(az-R*t)*c*t**(kap-1)*math.exp(-t*t-R*t)*
                    (R*t)**az/gamma(az),0,np.inf)[0]
    dh=1e-3
    close(Bd(1),(B(R*math.exp(dh))-B(R*math.exp(-dh)))/(2*dh),4e-6)
    close(Bd(2),(B(R*math.exp(dh))+B(R*math.exp(-dh))-2*B(R))/dh**2,5e-5)
print("Gamma tails and moving-cut derivative limits pass.")

# Leading score and broadened relative rank-six Gaussian first/two marks.
y,h,r=sp.symbols("y h r",positive=True)
k,nu,coef=sp.symbols("k nu coef",real=True)
e=1/sp.sqrt(y)
rho=e**(k+nu)*sp.exp(-h*r-e**2*r**2)
D=lambda f:y*sp.diff(f,y)
score=r*r/y-(k+nu)/2
assert sp.simplify(D(rho)/rho-score)==0
assert sp.simplify(D(D(rho))/rho-(score**2-r*r/y))==0
u=sp.symbols("u",nonnegative=True)
z=sp.symbols("z",positive=True)
# For u=C/y, Dlog(1+u)=-u/(1+u).  Fixed hr=z(1+u).
Q=(1+u)**(-3)*sp.exp(-h*r/(1+u))
Du=lambda f:-u*sp.diff(f,u)
ell=-u/(1+u)
Zp=h*r/(1+u)
sc=(Zp-3)*ell
assert sp.simplify(Du(Q)/Q-sc)==0
assert sp.simplify(Du(Du(Q))/Q-(sc**2-Zp*ell**2+(Zp-3)*Du(ell)))==0
for uu in [0.,.001,.1,2.,50.]:
    rr=.7
    norm=quad(lambda hh:hh**2*(1+uu)**(-3)*math.exp(-hh*rr/(1+uu)),
                0,np.inf)[0]
    close(norm,2/rr**3)
    def score_int(hh,j):
        zz=hh*rr/(1+uu); ee=-uu/(1+uu)
        sc0=(zz-3)*ee
        factor=sc0 if j==1 else sc0**2-zz*ee**2+(zz-3)*uu/(1+uu)**2
        return hh**2*(1+uu)**(-3)*math.exp(-zz)*factor
    for j in [1,2]:
        assert abs(quad(lambda hh:score_int(hh,j),0,np.inf,epsabs=1e-10)[0]) < 5e-8
print("Normalised leading and actual broadened-Gaussian scores pass.")

# Finite short strip and its log h/L derivatives. The direct numerical
# integral uses the polynomials rather than differentiating the formula.
for m in [0,1,2,5]:
    L=1.7
    for hh in [0.,.001,.4,3.,100.]:
        # exact integrals of actual heat factor (source Taylor at J=0)
        terms=[quad(lambda t:t**m*math.exp(-hh*t)*f(hh*t),0,L)[0]
               for f in [lambda x:1,lambda x:-x,lambda x:x*x-x]]
        bnd=4*min(L**(m+1)/(m+1),
                  gamma(m+3)/hh**(m+1) if hh else math.inf)
        assert all(abs(v)<=bnd for v in terms)
        if hh:
            step=.0001
            f=lambda hv:quad(lambda t:t**m*math.exp(-hv*t),0,L)[0]
            close(terms[1],(f(hh*math.exp(step))-f(hh*math.exp(-step)))/(2*step),5e-6)
            close(terms[2],(f(hh*math.exp(step))+f(hh*math.exp(-step))-2*f(hh))/step**2,2e-3)

# Two log-length variations of closed or open massless heat tails. Check
# coefficients against direct quadrature at changing L; uniform source test
# includes nonzero and zero D/P.
for d,A,B in [(4,0.,0.),(6,.25,.03),(6,40.,0.),(10,0.,.5)]:
    L=2.
    alpha=1-d/2
    f=lambda L:mp.quad(lambda t:t**(-mp.mpf(d)/2)*mp.exp(-A/t-B*t),[L,mp.inf])
    for j in [1,2]:
        def integ(u):
            xx=mp.mpf(A)/(L*u); yy=mp.mpf(B)*L*u
            sc=alpha+xx-yy
            factor=sc if j==1 else sc**2-xx-yy
            return L**alpha*u**(-mp.mpf(d)/2)*mp.exp(-xx-yy)*factor
        actual=mp.quad(integ,[1,mp.inf])
        ref=mp.diff(lambda v:f(L*mp.exp(v)),0,j)
        assert mp.almosteq(actual,ref,rel_eps=mp.mpf("1e-35"),abs_eps=mp.mpf("1e-35")),(d,j,actual,ref)
print("Finite short-strip and heat-background derivatives pass.")

# Actual identity-channel primitive residual: x=A0 q(1+B0 q+C0 q²).
# Vary d,A0,B0 and q with bounded logarithmic derivatives, including moving
# cutoff. Subtract divergent and chart terms with the same signs.
def collision(eta,v):
    q=eta*mp.exp(v/10)
    dd=mp.mpf(".2")*mp.exp(-v/2)+mp.mpf(".03")
    aa=mp.mpf("1.2")*mp.exp(v/8)
    bb=mp.mpf(".3")+v/16
    xx=aa*q*(1+bb*q+q*q/7)
    P=-xx**(-1-2*dd)/4
    lead=-aa**(-1-2*dd)*q**(-1-2*dd)/4
    chart=(1+2*dd)*bb*aa**(-1-2*dd)*q**(-2*dd)/4
    return P-lead-chart
for j in range(3):
    vals=[abs(mp.diff(lambda v:collision(mp.mpf(eta),v),0,j)) for eta in ["1e-3","1e-5","1e-7"]]
    assert vals[-1]<vals[0]*mp.mpf(".08")
    for eta,val in zip([mp.mpf("1e-3"),mp.mpf("1e-5"),mp.mpf("1e-7")],vals):
        # Loose d*=.3 upper bound, includes two logarithms.
        assert val<20*eta**mp.mpf(".4")*(1+mp.log(eta)**2)

# Exact mathematical escaping tail. Leading numerator integral is finite at
# h in [1,2] and admits dominated epsilon expansion. Check constant by an
# independent r,h integration for small epsilon.
hh=sp.symbols("hh",positive=True)
p=(hh-1)**3*(2-hh)**3
exact=sp.integrate(sp.expand(p)/hh**8,(hh,1,2))
assert exact==sp.Rational(1,2240)
const=sp.simplify(sp.gamma(10)/sp.gamma(sp.Rational(7,2))*exact)
assert const==432/(5*sp.sqrt(sp.pi))
for ee in [.03,.01,.003]:
    v=quad(lambda h:((h-1)*(2-h))**3*h*h*
           quad(lambda r:r**9*math.exp(-h*r-(ee*r)**2),0,np.inf)[0],
           1,2)[0]/gamma(3.5)
    close(v,float(const),max(.0002,110*ee**2))
print("Identity collision and escaping countermodel pass; coefficient",const)

print("D383 checks passed. No microscopic physical E inferred.")
