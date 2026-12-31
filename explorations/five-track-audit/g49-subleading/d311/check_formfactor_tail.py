"""Exact angular/radial coefficients, tail estimates, and independent mixed-disk kernel audit."""
import math
import sympy as s
from scipy.integrate import quad
from scipy.special import gamma, digamma
# exact two-photon neutral kernel substitution
v,p,alpha=s.symbols('v p alpha',positive=True)
t=(1-v)**2/(1+v)**2
jac=-s.diff(t,v)
b=alpha/4*(1+t)/(((1-v)/(1+v))*(1-t)**2)
# sqrt(t)=(1-v)/(1+v), 0<v<1
f=-alpha*p/2/(1-t)**2
assert s.simplify(s.powdenest((b+f)*jac,force=True)-alpha/8*((1-p)/v**2+1+p))==0
assert s.simplify((1-p)/(p-1)+(1+p)/(p+1))==0
assert s.simplify((t+1/t-2)/(1-t)**2-1/t)==0
for pp in [0.0001,.01,.1,.5]:
    I=4*quad(lambda x: math.expm1(pp*math.log(x))/(1-x*x),0,1,epsabs=1e-11)[0]
    expected=2*(digamma(.5)-digamma((1+pp)/2))
    assert abs(I-expected)<1e-9
    print('subtracted mixed kernel',pp,I,-pp*I/2)
# isolated exact three-point factors: ratios at any N even
for N in [0,2,4,8]:
    I=.5*gamma((N+3)/2)
    c1=-3*gamma((N+2)/2)/gamma((N+3)/2)
    c2=12/(N+1)
    for b0 in [.02,.005,.001]:
        m=quad(lambda R:R**(N+2)*math.exp(-R*R)*(R/(R+b0))**3,0,math.inf,epsabs=1e-11)[0]/I
        # Monotone Taylor remainder; first omitted derivative sign
        assert 0<=m-(1+c1*b0)<=c2*b0*b0+1e-11
        assert m<=1+c1*b0+c2*b0*b0+1e-11
    print('isolated form-factor N=',N,'linear,quadratic',c1,c2)
# Check leading tail exact incomplete gamma and inequality
for N in [0,4]:
    a=.001; Lam=1.2
    den=.5*gamma((N+3)/2)*a**(-(N+3)/2)
    H=Lam*Lam
    exact=quad(lambda r:r**(N+2)*math.exp(-a*r*r-H*r)*(1+H*r+(H*r)**2/2),0,math.inf,epsabs=1e-11)[0]/den
    bound=(gamma(N+3)+gamma(N+4)+gamma(N+5)/2)*H**(-N-3)/den
    alternative=2*gamma(N+6)/(gamma(3)*(N+3)*gamma((N+3)/2))*a**((N+3)/2)*Lam**(-2*N-6) # simplified below
    # direct h-integral expression: 2Γ(N+6)/[Γ(3)(N+3)Γ((N+3)/2)]
    assert abs(bound/alternative-1)<1e-12
    assert exact<=bound
    print('tail N=',N,'exact',exact,'bound',bound)
print('PASS')
# paired auxiliary determinant and saddle correction for a specified B r (xi^1)^2 term
B,beta,r,a,C=s.symbols('B beta r a C',positive=True)
G=(1-4*B*r/C)**(-s.Rational(1,2))*s.exp(-a*r*r*((1-4*B*r/C)**(-1)-1))
assert s.simplify(s.diff(G,B).subs(B,0)-(2*r/C-4*a*r**3/C))==0
AA=32*B+16*s.pi**3*beta; BB=-64*B
p0=AA+2*BB;p1=AA+3*BB;p2=BB
assert s.simplify(p0-16*(s.pi**3*beta-6*B))==0
assert s.simplify(p1-16*(s.pi**3*beta-10*B))==0
assert s.simplify((p0+2*p1+4*p2)/3-16*(s.pi**3*beta-14*B))==0
print('PASS: auxiliary coefficient and FP ratio in common quotient')
# Canonical source-dependent w transformation: real complex-doublet measure has det 1.
L=s.symbols('L',real=True)
A,Bb,Cc,Dc,Ee,Ff=0,0,-4*L,2*L,2*L,0
assert s.expand(A+2*Bb+Ff)==0 and s.expand(A+3*Bb+2*Cc+2*Dc+2*Ee)==0 and s.expand(Bb+2*Cc+4*Ee)==0
print('PASS: source-dependent w transport quotient')
