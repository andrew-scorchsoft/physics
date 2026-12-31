"""D365 exact source and actual fixed-stub auxiliary-cell checks.
No assertion of full physical two-top or four-photon string coefficient.
"""
import sympy as s
from scipy.integrate import quad
from scipy.special import gamma
import numpy as np
X,Z,B,y,C0,R,hE,beta,t=s.symbols('X Z B y C0 R hE beta t',positive=True)
def DB(f): return s.expand(y*s.diff(f,y))
# Gaussian exceptional ξ=a imaginary-line real integration with linear source.
# Z_b=Cb^2/4, C=pi^3 y, X=R^2/(16C).
m1=s.Rational(1,2)-X
m2b=X**2-3*X+s.Rational(3,4)
def expect_b(f):
    f=s.Poly(s.expand(f),B)
    return s.expand(f.coeff_monomial(1)+f.coeff_monomial(B)*m1+f.coeff_monomial(B**2)*m2b)
Qraw=-s.Rational(9,2)-B+Z/2
directraw=-s.Rational(9,2)-2*B+Z/4
Qpost=X+Z/2-5
directpost=-5+Z/4
assert s.expand(expect_b(Qraw)-Qpost)==0
assert s.expand(expect_b(Qraw**2+directraw)-(Qpost**2+directpost))==0
def gamma_expect(f,x,k):
    poly=s.Poly(s.expand(f),x)
    return s.simplify(sum(c*s.rf(k,n[0]) for n,c in poly.terms()))
def eXZ(f):
    return gamma_expect(gamma_expect(f,Z,3),X,s.Rational(7,2))
assert eXZ(expect_b(Qraw**2))/4==-s.Rational(9,16)
assert eXZ(expect_b(directraw))/4==s.Rational(9,16)
assert eXZ(Qpost**2)/4==s.Rational(17,16)
assert eXZ(directpost)/4==-s.Rational(17,16)
P=s.expand(gamma_expect(Qpost**2+directpost,Z,3))
assert s.expand(P-((X-s.Rational(7,2))**2-s.Rational(7,2)))==0
assert gamma_expect(P,X,s.Rational(7,2))==0
assert gamma_expect(X-s.Rational(7,2),X,s.Rational(7,2))==0
print('Raw exceptional ξ, fixed Einstein χ and post-χ source cumulants all reconcile exactly.')

# Riemann normal canonical top variation of ξ kinetic inverse.
T,bk=s.symbols('T bk')
CT=1+s.I*bk*T/s.sqrt(2)-bk**2*T**2/2
assert s.series(1/CT,T,0,3).removeO().expand().coeff(T,2)==0
assert s.simplify(s.series(CT**(-3)*s.exp(-B*(CT-1)),T,0,3).removeO().expand().coeff(T,2)+bk**2*(B**2+4*B+6)/4)==0
print('Canonical two-top quadratic inverse-kinetic contact cancels sequential contacts.')

# General radial moments after saturation, correction y^-b R^q h^p.
q,p,b=s.symbols('q p b')
rr=s.simplify(b-q/2+p/2)
print('General monomial relative grade r=',rr,'; double top factor r(r-1)/4.')
# qh neutral density conditional example
m2=s.gamma(4)/s.gamma(s.Rational(7,2))
assert s.simplify(3*s.gamma(3)/s.gamma(s.Rational(7,2))-m2)==0
assert s.simplify(m2/(4*s.pi**s.Rational(3,2)))==4/(5*s.pi**2)

# Displaced auxiliary source a/y * exp(-beta*hE/sqrt(y)).
f=C0/y*s.exp(-beta*hE/s.sqrt(y))
bf=s.simplify((DB(DB(f))+DB(f))/4/f)
assert s.simplify(bf-(beta**2*hE**2/y-3*beta*hE/s.sqrt(y))/16)==0
# Actual cell dimensionless I(eps) derivatives: independent gamma evaluations.
r,z=s.symbols('r z',positive=True)
E_r=lambda n: s.gamma(s.Rational(7,2)+s.Rational(n,2))/s.gamma(s.Rational(7,2))
E_z=lambda n: s.rf(3,n)
assert s.simplify(E_r(1)*E_z(1)-3*m2)==0
assert s.simplify((E_r(2)-1)*E_z(2))==30
assert s.simplify((E_r(3)-3*E_r(1)+E_r(-1))*E_z(3)-80*m2)==0
eps=s.symbols('eps')
I=1+3*m2*eps+15*eps**2+80*m2*eps**3/s.Integer(6)
H=s.expand((eps**2*s.diff(I,eps,2)-eps*s.diff(I,eps))/16)
assert s.simplify(H-(-3*m2*eps/16+5*m2*eps**3/2))==0
print('Known ξ cell derivatives: normalized I1=3m2, I2=30, I3=80m2; fixed-stub Hessian cubic term verified.')

# y-dependent beta exact chain and coefficient of ordinary contamination.
bl=s.Function('beta')(y)
ep=bl/s.sqrt(y)
V=DB(ep); W=DB(DB(ep))+DB(ep)
assert s.simplify(V-(DB(bl)-bl/2)/s.sqrt(y))==0
assert s.simplify(W-(DB(DB(bl))-bl/4)/s.sqrt(y))==0
assert s.simplify(V**2+ep*W-(DB(bl)**2-bl*DB(bl)+bl*DB(DB(bl)))/y)==0
print('Variable stub chain rule, ordinary regulator term and fixed-stub cancellation checked.')

# Independent exact chart R'=R exp(-βh/2), h'=h exp(+βh/2), Jacobian.
h=s.symbols('h',positive=True)
n=s.symbols('n',nonnegative=True)
power=2*n+5
J=s.Matrix([R*s.exp(-beta*h/2),h*s.exp(beta*h/2)]).jacobian([R,h])
assert s.simplify(J.det()-(1+beta*h/2))==0
ratio=s.exp((power-2)*beta*h/2)/(1+beta*h/2)
assert s.simplify(s.diff(ratio,h).subs(h,0)-(n+1)*beta)==0
print('Exact field chart preserves hR and softened quartic; density first shift (n+1)βh.')

# Numerically integrate actual finite softened kernel I via two independent
# charts (r,z) and exact Lambert transport at small ε. This verifies the first
# derivative and gives a nonzero auxiliary-cell regular response, not SFT matching.
from scipy.special import lambertw
I0=gamma(3.5)*gamma(3)/2
def integrate(e,transport=False):
    def outer(r):
        if transport:
            def fun(z):
                hp=e*z/(2*r)
                w=lambertw(hp).real
                # ratio exp((p-2)*w)/(1+w) for p=9; stable over region.
                return z*z*np.exp(-z+7*w)/(1+w)
            return r**6*np.exp(-r*r)*quad(fun,0,80,epsabs=1e-10)[0]
        def fun(z):return z*z*np.exp(-z-r*r*np.exp(-e*z/r))
        return r**6*quad(fun,0,80,epsabs=1e-11)[0]
    return quad(outer,1e-8,20,epsabs=1e-10)[0]/I0
for e in (0.002,0.01,0.04):
    v=integrate(e);u=integrate(e,True)
    assert abs(v-u)<1e-8,(e,v,u)
    print(f'epsilon={e:.3g}: original I/I0={v:.12f}, transformed={u:.12f}; difference {v-u:.2g}')
