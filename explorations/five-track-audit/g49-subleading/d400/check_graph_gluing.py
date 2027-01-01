"""Exact and independent numerical checks of fixed-determinant graph gluing.
No actual M5 UV contact is assumed. Run in this directory.
"""
import math
import sympy as S
from scipy.integrate import quad
from scipy.special import kve, gamma

X,Y=S.symbols("X Y", positive=True)
u=(1-X)/Y; c=(X**2+Y**2-X)/Y; d=X/Y
assert S.simplify(u*c+u*d+c*d)==1
a=S.factor(u+c+d); b=S.factor(u*c*d)
L=lambda f:S.factor(Y**2*(S.diff(f,X,2)+S.diff(f,Y,2)))
N=lambda f:S.factor((-Y*S.diff(f,X)).subs(X,0))
assert N(a)==1 and N(b)==-1
assert S.simplify(L(a)-2*a)==0
assert S.simplify(L(b)-12*b+2*a)==0
# The known bulk four-graviton shape Green--Vanhove (3.9).
A=a-5*b
assert S.simplify(L(A)-12*A)==0 and N(A)==6
# For symmetric polynomials every side is a permutation of d=0.
A_,B_=S.symbols("a b")
F=S.Poly(sum((m+2*n+1)*A_**m*B_**n for n in range(3) for m in range(5)), A_,B_).as_expr()
wall=(S.diff(F,A_)-S.diff(F,B_)).subs({A_:Y+1/Y,B_:0}, simultaneous=True)
assert S.simplify(N(F.subs({A_:a,B_:b},simultaneous=True))-wall)==0
w1=a+b; w2=a*a+2*a*b; w3=w2+3*b*b
assert N(w1)==0 and N(L(w1))==-12
assert N(w2)==0 and S.simplify(N(L(w2))+36*(Y+1/Y))==0
assert N(w3)==N(L(w3))==0 and S.simplify(N(L(L(w3)))-1440*(Y+1/Y))==0
# Direct Fermi-coordinate odd parts, independent of the Laplacian recurrence.
A0,C,D=S.symbols("A0 C D")
af=A0*C-D; bf=D+2*D**3-A0*C*D**2
odd=lambda f:S.expand((f-f.subs(D,-D))/2)
assert odd(af+bf)==2*D**3
assert odd(af**2+2*af*bf)==6*A0*C*D**3
assert odd(af**2+2*af*bf+3*bf**2)==-12*A0*C*D**5
# Geodesic normal reflection uniqueness: at fixed tangential coordinate the
# odd part of a degree-p polynomial consists of sinh(m rho), m=1,..,p.
# Vanishing odd derivatives through 2p-1 makes its Vandermonde invertible.
for p in range(1,9):
    M=S.Matrix([[m**(2*j+1) for m in range(1,p+1)] for j in range(p)])
    rhs=S.prod(range(1,p+1))*S.prod(k*k-j*j for k in range(2,p+1) for j in range(1,k))
    assert M.det()==rhs and rhs>0
# Verify metric and dist formula for Fermi coordinates.
r,s,s0=S.symbols("r s s0", real=True)
xf=S.exp(s)*S.tanh(r); yf=S.exp(s)/S.cosh(r)
for i,j,expected in [(r,r,1),(r,s,0),(s,s,S.cosh(r)**2)]:
    assert S.trigsimp(S.simplify((S.diff(xf,i)*S.diff(xf,j)+S.diff(yf,i)*S.diff(yf,j))/yf**2-expected))==0
E=(xf**2+yf**2+S.exp(2*s0))/(yf*S.exp(s0)) # cosh dist * 2
assert S.simplify(S.expand(E-2*S.cosh(r)*S.cosh(s-s0)).rewrite(S.exp))==0
print("exact symmetric wall rows, Green--Vanhove benchmark, Fermi odd parts and Vandermonde pass")

# Independent half-plane quadrature of the ODD part of each weight.
# s integral exact: 2 K0 or 2 A_saddle K1 (coefficient A(s)=2 cosh(s)).
# Set v=cosh(rho)=1+x/(2 pi y); exp(+2 pi y) K_n(2 pi y+x)=e^-x kve.
# Difference between ideal triangle and half-plane away from the saddle is
# exponentially small, so only the odd part can produce these half powers.
def scaled_odd(y,t,case):
    alpha=2*math.pi*y; As=t+1/t
    def g(x):
        a=x/alpha; v=1+a; v2m1=a*(2+a)
        if case==1: factor=4*v*v2m1; nu=0; R=1.5
        elif case==2: factor=12*As*v*v*v2m1; nu=1; R=1.5
        else: factor=-24*As*v*v*v2m1**2; nu=1; R=2.5
        return math.exp(-x)*factor*kve(nu,alpha+x)*y**R
    # 12 oriented axis label saddles: 4 per geodesic, 3 geodesics.
    return 12*y/(t*alpha)*quad(g,0,70,epsabs=1e-12,epsrel=1e-11)[0]
for t in [0.7,1.0,1.4]:
    As=t+1/t
    targets=[12/(math.pi**2*t),36*As/(math.pi**2*t),-144*As/(math.pi**3*t)]
    for case,target in enumerate(targets,1):
        e1=abs(scaled_odd(100,t,case)/target-1)
        e2=abs(scaled_odd(1000,t,case)/target-1)
        assert e2<0.006 and e2<e1
        print("t",t,"case",case,"relative quadrature errors",e1,e2)

# Finite contact h(t,Y)=(Y+1/Y)-(t+1/t), at either reciprocal axis saddle.
# Independent direct integral in s-log(t), and scaled Bessel evaluation.
def contact(y,t):
    alpha=2*math.pi*y; ss=math.log(t); A=t+1/t
    def f(w):
        z=w/math.sqrt(alpha)
        h=2*math.sinh(z/2)**2 # cosh(z)-1, stable near zero
        return A*h*math.exp(-alpha*h)/math.sqrt(alpha)
    # odd term in h about log(t) integrates to zero, with identical even exponent.
    direct=4*y/t*quad(f,-14,14,epsabs=1e-12,epsrel=1e-11)[0]
    bessel=8*y/t*A*(kve(1,alpha)-kve(0,alpha))
    assert math.isclose(direct,bessel,rel_tol=1e-8,abs_tol=1e-12)
    return bessel
for t in [0.7,1,1.4]:
    expected=(t+1/t)/(math.pi*t)
    assert math.isclose(contact(100,t)*math.sqrt(100),expected,rel_tol=0.003)
    assert math.isclose(contact(1000,t)*math.sqrt(1000),expected,rel_tol=0.0003)
# Symbolic half-order and next residual via recurrence, with y target cusp.
pi=S.pi
T=S.symbols("T", positive=True)
As=T+1/T
# q source -24 As/t sqrt(y) * (1+3/(16 pi y)+...)
c12=-24*As/T/(2*pi)
c32=S.simplify((-24*As/T*3/(16*pi)-(S.Rational(3,4)-6)*c12)/(6*pi))
h12=As/(pi*T); h32=-3*As/(16*pi**2*T)
assert S.simplify(c12+12*h12)==0
assert S.simplify(c32+12*h32+S.Rational(27,2)*As/(pi**2*T))==0
print("contact direct side quadrature and half-order/next residual pass")

# Full homogeneous radial factorisation. For a single pair of nonzero
# lattice vectors with arbitrary positive target norm lambda1,lambda2,
# first integrate t and then numerical Y; compare product of Mellin gamma.
for r0,j in [(7,1),(7,-1),(6,2),(8,0),(8,1)]:
    for lam1,lam2 in [(0.7,2.3),(2.0,1.2)]:
        sm=(r0-j)/2; sp=(r0+j)/2
        def f(Y):
            return Y**(j-1)*(lam1/Y+lam2*Y)**(-r0)
        numerical=gamma(r0)*math.pi**(-r0)*quad(f,0,math.inf,epsabs=1e-13)[0]
        exact=gamma(sm)*gamma(sp)/(2*math.pi**r0)*lam1**(-sm)*lam2**(-sp)
        assert math.isclose(numerical,exact,rel_tol=1e-9)
print("homogeneous radial Mellin factorisation passes")
