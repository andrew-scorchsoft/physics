#!/usr/bin/env python3
"""Exact algebra and independent numeric checks for the actual D360 p8 band test."""
import math
import sympy as s
from scipy.integrate import quad
from scipy.special import kve

X,Y=s.symbols('X Y', positive=True)
a,b,e=(1-X)/Y,(X*X+Y*Y-X)/Y,X/Y
P,R=a+b+e,a*b*e
assert s.simplify(a*b+a*e+b*e-1)==0
assert s.simplify(sum(i*(P-i)**2 for i in (a,b,e))-P-3*R)==0
assert s.simplify(sum(P-i for i in (a,b,e))-2*P)==0
D=lambda f:s.expand(Y**2*(s.diff(f,X,2)+s.diff(f,Y,2)))
assert s.simplify(D(P)-2*P)==0
assert s.simplify(D(R)-12*R+2*P)==0
assert s.simplify((-Y*s.diff(P,X)).subs(X,0)-1)==0
assert s.simplify((-Y*s.diff(R,X)).subs(X,0)+1)==0
# Confirm edge weight and IBP radial powers independently.
u,c,d=s.symbols('u c d',positive=True)
w=s.sqrt(u*(c+d)+c*d)
F=s.Function("F")
expr=2*s.diff(F(w),u)+u*s.diff(F(w),u,2)
target=(c+d)/w*s.Subs(s.diff(F(Y),Y),Y,w)+u*(c+d)**2/4/w**2*s.Subs(s.diff(F(Y),Y,2),Y,w)-u*(c+d)**2/4/w**3*s.Subs(s.diff(F(Y),Y),Y,w)
assert s.simplify(expr-target)==0
assert s.simplify(((7*P-3*R)/12)-sum((P-i)-i*(P-i)**2/4 for i in (a,b,e))/3)==0
assert s.simplify(((P+3*R)/12)-sum(i*(P-i)**2/4 for i in (a,b,e))/3)==0
t,n1,n2,m1,m2=s.symbols('t n1 n2 m1 m2',real=True,nonzero=True)
L=t*n2*n2+m1*m1/t; M=t*n1*n1+m2*m2/t; k=n1*m1+n2*m2
assert s.expand(L*M-k*k-(t*n1*n2-m1*m2/t)**2)==0
# Check source coefficients at all symbolic k: ODE enhanced sqrt(y) term.
kk=s.symbols('k',positive=True)
f=s.exp(-2*s.pi*kk*Y)/s.sqrt(Y)
for j in (1,3):
    op=Y**2*(s.diff(f,Y,2)-4*s.pi**2*kk**2*f)-j*(j+1)*f
    assert s.simplify(op/(f*Y)-2*s.pi*kk-(s.Rational(3,4)-j*(j+1))/Y)==0
pHalf=-6/(s.pi*t);rHalf=6/(s.pi*t)
assert s.simplify((7*pHalf-3*rHalf)/12+5/(s.pi*t))==0
assert s.simplify((pHalf+3*rHalf)/12-1/(s.pi*t))==0
# Numeric proper-time test with a single physical KK Gaussian, c,d fixed.
pol=(Y-1)**3*(2-Y)**3
ff=[s.lambdify(Y,s.diff(pol,Y,i),'math') for i in range(3)]
for cc,dd,aa,bb in [(0.4,0.6,1.2,0.8),(1.1,1.3,0.2,0.6),(2.1,2.2,0.4,0.5)]:
    C=cc+dd
    lower=max(0,(1-cc*dd)/C); upper=max(0,(4-cc*dd)/C)
    V0=math.sqrt(cc*dd)
    def vals(uu):
        det=C*uu+cc*dd
        vol=math.sqrt(det)
        g=math.exp(-aa*uu-bb)/det**2
        gu=g*(-aa-2*C/det)
        guu=g*((aa+2*C/det)**2+2*C*C/det**2)
        if not 1<=vol<=2:return 0.,0.,0.
        fv,fp,fpp=[z(vol) for z in ff]
        fu=fp*C/(2*vol)
        fuu=fpp*C*C/(4*vol*vol)-fp*C*C/(4*vol**3)
        return uu*fv*guu, g*(2*fu+uu*fuu), uu*(fv*guu+2*fu*gu+fuu*g)
    contact=(ff[0](V0)*math.exp(-bb)/(cc*dd)**2) if 1<=V0<=2 else 0.
    v=[quad(lambda q:vals(q)[i],lower,upper,epsabs=1e-12)[0] for i in range(3)]
    assert abs(v[0]-contact-v[1])<1e-10,(v,contact)
    assert abs(v[2]-contact)<1e-10,(v,contact)
    print("band IBP and matched companion",cc,dd,v[0]-contact)
# A concrete positive compact band; exact integrals verify radial factor.
moment=s.integrate(pol/Y**4,(Y,1,2))
assert s.simplify(s.integrate((-5*s.diff(pol,Y)+Y*s.diff(pol,Y,2))/Y**3,(Y,1,2))+9*moment)==0
assert moment.evalf()>0
print("positive radial moment",moment, moment.evalf(12))
# Independent edge-normal saddle: integrate exact odd part -X/Y over half-plane.
# Label n=w=(1,0) at Y=t has E=t/Y+Y/t+X^2/(tY).
# Integrate X>=0 analytically, then Y=e^v*t over R.  This extends the upper-X
# side beyond the ideal triangle only exponentially near the fixed interior side saddle.
for tt in [0.7,1.,1.5]:
    for yy in [30.,100.]:
        # y/t times dX dY/Y^2 times -X/Y times exp(-pi*y*(E-2))
        # X integral tY/(2*pi*y) -> -1/(2*pi) int dY/Y^2 times exp(...)
        # substitute v=log(Y/t).
        num=-math.sqrt(yy)/(2*math.pi*tt)*quad(
            lambda v: math.exp(-2*math.pi*yy*(math.cosh(v)-1)-v),-5,5,epsabs=1e-13)[0]
        truth=-1/(2*math.pi*tt)
        # integral of odd normal term tends to truth; exact K_1 expression.
        exact=-math.sqrt(yy)*kve(1,2*math.pi*yy)/(math.pi*tt)
        assert abs(num-exact)<1e-11
        assert abs(num/truth-1)<0.003
        # Independent direct formula for the actual two axis actions.
        # Integrate the exact X-linear odd component using each Gaussian coefficient,
        # retaining the original Y measure and action rather than assuming equality.
        def direct_axis(axis):
            Y0=tt if axis==0 else 1/tt
            def integrand(v):
                Yv=Y0*math.exp(v)
                E0=(tt/Yv+Yv/tt) if axis==0 else (tt*Yv+1/(tt*Yv))
                aX=1/(tt*Yv) if axis==0 else tt/Yv
                xmoment=1/(2*math.pi*yy*aX)
                return (-yy/tt)*xmoment/(Yv**2)*math.exp(-math.pi*yy*(E0-2))
            return math.sqrt(yy)*quad(integrand,-5,5,epsabs=1e-13)[0]
        assert abs(num-direct_axis(0))<1e-12
        assert abs(num-direct_axis(1))<1e-12
        # direct Bessel boundary J0 leading check, 4 axis labels
        coeff=8*math.sqrt(yy)*kve(0,2*math.pi*yy)/tt
        assert abs(coeff/(4/tt)-1)<.001
    print("boundary source and odd saddle coefficient",tt,num,truth)
# Enumerate actual nonaxial resonances for k=2..6 and axial multiplicities.
import itertools
from fractions import Fraction
for K in range(1,7):
    axial=0; resonant={}
    for N1,N2,W1,W2 in itertools.product(range(-K,K+1),repeat=4):
        if N1*W1+N2*W2!=K:continue
        A=N1*N2;B=W1*W2
        if A==B==0:
            # Equality at all t occurs only if n,w share one axis.
            assert (N1==W1==0) or (N2==W2==0)
            axial+=1
        elif A and B and A*B>0:
            assert N1*W1>0 and N2*W2>0
            z=Fraction(B,A);resonant[z]=resonant.get(z,0)+1
    assert axial==4*sum(K%d==0 for d in range(1,K+1))
    if K==1:assert not resonant
    if K==2:assert resonant=={Fraction(1):4}
    print("charge",K,"axial",axial,"resonances",resonant)
print("all physical p8 band tests passed")

# Ordered large-t, fixed-y cusp moments for the actual p8 P/R weights.
assert s.simplify(s.integrate(P,(X,0,1))-(Y+5/(6*Y)))==0
assert s.simplify(s.integrate(R,(X,0,1))-(1/(6*Y)-1/(30*Y**3)))==0
for K in [1,2,4,7]:
    yy=1.3;tt=7.1;a0=2*math.pi*K*yy
    def divsigma(power):
        return sum(d**power for d in range(1,K+1) if K%d==0)
    def th(q):
        return 2*math.sqrt(yy/q)*sum(math.exp(-math.pi*yy*(d*d*q+(K/d)**2/q-2*K)) for d in range(1,K+1) if K%d==0)
    cp=3/tt*quad(lambda q:th(q)*(tt/q+5*q/(6*tt)),0,math.inf,epsabs=1e-11)[0]
    cr=3/tt*quad(lambda q:th(q)*(q/(6*tt)-q**3/(30*tt**3)),0,math.inf,epsabs=1e-11)[0]
    ep=6*divsigma(-1)+5*K*divsigma(-3)/tt**2*(1+1/a0)
    er=K*divsigma(-3)/tt**2*(1+1/a0)-K**3*divsigma(-7)/(5*tt**4)*(1+6/a0+15/a0**2+15/a0**3)
    assert abs(cp/ep-1)<1e-8
    assert abs(cr/er-1)<1e-8
assert s.simplify(s.integrate((7*s.diff(pol,Y)/Y**2+s.diff(pol,Y,2)/Y),(Y,1,2))-16*s.integrate(pol/Y**3,(Y,1,2)))==0
print("ordered P/R cusp moments and radial artifact pass")
