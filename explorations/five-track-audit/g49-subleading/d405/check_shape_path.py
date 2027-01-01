"""Finite-stub Ramond wall, varying the interior endpoint interpolation only.
Derived against the D404 exact geometry; no full-physical-amplitude claim.
"""
from math import atan, pi, sin, cos, tan, exp, log, sqrt
from scipy.integrate import quad
import sympy as S

def difference(alpha,lam,eps,n=8):
    L=alpha*lam
    C=(.5-3/(8*L**2))*(4*L**2+1)/(4*L**2-1)
    def integrand(y):
        b=exp(y)
        s=2*b/(1+b*b)
        c=(1-b*b)/(1+b*b)
        x=2*L*b
        B=(x-1)**2/x**3
        dB=(-x*x+4*x-3)/x**3
        f=(C+eps*B)*c
        df=eps*dB*c-(C+eps*B)*s*s
        h=1/(alpha*L*s)
        k=h*c-f/alpha
        dk=-h-df/alpha
        R=1+h*h-k*k
        D=sqrt(R*R-4*h*h)
        rho=2*h/(R+D)
        q=rho*rho
        dT=(c*R-2*c*h*h-2*k*dk)/D
        r=b*sqrt((1-(h+k)**2)/(1-(h-k)**2))
        u=2*atan(r)
        Z=(b-r)/(b+r)
        P=16
        K=-.5/tan(u)
        for m in range(1,n+1):
            P*=((1+q**m)/(1-q**m))**8
            K+=sin(2*m*u)*(4*Z**(2*m)/(1-q**(2*m))-2*q**m/(1-q**m))
        return -P*K*dT-8*c*c/s
    return 2*quad(integrand,-log(2*L),0,epsabs=1.e-7,epsrel=1.e-8)[0]

def exact_coefficient():
    x,e=S.symbols('x e',positive=True)
    f=S.Rational(1,2)+e*(x-1)**2/x**3
    density=20/x**4-4*f/x**3+2*(1/x-f)*S.diff(f,x)/x
    d=S.diff(2*f/x**2-f**2/x,x)
    assert S.simplify(density-20/x**4-d+f**2/x**2)==0
    val=S.simplify(16*S.integrate(S.expand(density),(x,1,S.oo)))
    expected=S.Rational(272,3)-S.Rational(4,3)*e-S.Rational(16,105)*e**2
    assert S.simplify(val-expected)==0
    return e,val
if __name__=='__main__':
    e,v=exact_coefficient()
    print('Exact path coefficient:', v)
    for eps in (-2,0,1,2,4):
        target=float(v.subs(e,eps))
        vals=[difference(a,a,eps) for a in (80,160,320,640)]
        print('epsilon',eps,'target',target,'measured',vals)
        assert abs(vals[-1]-target)<0.012
    for r in (.25,.5,1.5):
        observed=difference(800,800*r,2)
        expected=r*float(v.subs(e,2))
        print('ratio',r,'observed',observed,'expected',expected)
        assert abs(observed-expected)<.02
    print('All shape-path checks passed.')
