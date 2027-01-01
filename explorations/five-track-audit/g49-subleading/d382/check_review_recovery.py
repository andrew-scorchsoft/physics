"""Independent D382 recovery tests; not a calculation of the physical half-order."""
from fractions import Fraction
from itertools import combinations, product
import sympy as S
import mpmath as mp

# 1. D382 cut signatures, exact independent tensor-joint average.
# E[n_i n_j n_k n_l]=(delta_ij delta_kl+delta_ik delta_jl+
# delta_il delta_jk)/15, and E[n_i n_j]=delta_ij/3.
z=S.symbols('z',real=True)
# For unit e,e' with e.e'=z, E[(n.e)^2(n.e')^2]=(1+2 z^2)/15.
avg=S.expand((9+6*S.Rational(1,3)+(1+2*z*z)/15)/4)
assert avg==(83+z*z)/30 or S.simplify(avg-(83+z*z)/30)==0
assert avg.subs(z,1)==S.Rational(14,5)
s,t=S.symbols('s t')
u=-s-t; V=s*s+t*t+u*u
P=lambda x,y,z:x**4*(83*x*x+(y-z)**2)
assert S.expand(P(s,t,u)+P(t,u,s)+P(u,s,t)-21*V**3-240*(s*t*u)**2)==0
p=S.pi; M=S.symbols('M',positive=True)
B=p**4/M**8; lam=4*p**3/M**4; H=S.symbols('H')
# Each integrated identical phase is 1/(16pi). 2Im to coefficient of -log is divide 2pi.
assert S.simplify(4*(1/(16*p))*2*lam*B*S.Rational(5,3)/(2*p)-5*p**5/(3*M**12))==0
assert S.simplify(4*B**2/(16*p)/30/(2*p)-p**6/(240*M**16))==0
assert S.simplify(B/(16*p)*S.Rational(5,3)/(2*p)-5*B/(96*p**2))==0
eta=S.symbols('eta',positive=True)
C=S.symbols('C')
# Coefficient of small amplitude correction vs interference in its modulus square, for real log part.
assert S.expand((1+eta*C)**2).coeff(eta)==2*C
print("Independent spherical tensor moment, unitarity and form-factor/rate factors pass.")

# 2. Generic 3D polarisation ratio in a rational frame, symbolic rather than fixed numerical fixture.
w=S.symbols('w',real=True)
c=(1-w*w)/(1+w*w); d=2*w/(1+w*w)
L=S.Matrix([[1,0,S.I*c,-S.I*d],[0,1,S.I*d,S.I*c]])
assert S.simplify(L*L.T)==S.zeros(2)
br=lambda i,j:S.factor(L[:,i].row_join(L[:,j]).det())
ss,tt,uu=br(0,1)**2,br(0,2)**2,br(0,3)**2
assert S.simplify(ss+tt+uu)==0

# For each R-index there are precisely two occupied legs; coefficient of its delta^2 Q
# is the corresponding bracket. Reorder from R-major to leg-major for four flavours.
def coeff(states):
    pairs=[[i for i,st in enumerate(states) if A in st] for A in range(4)]
    if any(len(pair)!=2 for pair in pairs): return S.Integer(0)
    word=[4*leg+A for A,pair in enumerate(pairs) for leg in pair]
    crossings=sum(word[i]>word[j] for i,j in combinations(range(len(word)),2))
    return (-1)**crossings*S.prod(br(*pair) for pair in pairs)
A=((frozenset((0,1)),1/S.sqrt(2)),(frozenset((2,3)),1/S.sqrt(2)))
Bstate=((frozenset((0,1)),S.I/S.sqrt(2)),(frozenset((2,3)),-S.I/S.sqrt(2)))
def project(legs):
    return S.factor(sum(S.prod(a for st,a in q)*coeff([st for st,a in q]) for q in product(*legs)))
phot=coeff([set(range(4)),set(range(4)),set(),set()])
assert S.simplify(phot-ss**2)==0
assert S.simplify(project((A,A,A,A))-(ss**2+tt**2+uu**2)/2)==0
assert S.simplify(project((A,A,Bstate,Bstate))+tt*uu)==0
print("Independent combinatorial Grassmann projection passes with symbolic generic rational frame.")

# 3. Modular leading source and Hecke divisor normalization.
y=S.symbols('y',positive=True); a=S.symbols('a',positive=True); r=S.symbols('r',real=True)
Lmode=lambda f:S.simplify(y*y*(S.diff(f,y,2)-2*a*S.diff(f,y)))
assert S.simplify(Lmode(y**(-r))-(2*a*r*y**(1-r)+r*(r+1)*y**(-r)))==0
f=y**(-S.Rational(1,2))
for deg in range(1,5):
    f0=f
    for _ in range(deg):f0=S.expand(Lmode(f0))
    leading=S.simplify(S.limit(f0/y**(deg-S.Rational(1,2)),y,S.oo))
    expected=(2*a)**deg*S.prod(S.Rational(1,2)-j for j in range(deg))
    assert S.simplify(leading-expected)==0
    assert expected!=0
sig=lambda n,k: sum(Fraction(d)**k for d in S.divisors(n))
for n,m in product(range(1,41),repeat=2):
    for k in (-3,-1,1,2):
        assert sig(n,k)*sig(m,k)==sum(Fraction(d)**k*sig(n*m//(d*d),k) for d in S.divisors(S.gcd(n,m)))
print("Exact source recurrence, highest fractional term and Hecke divisor convolution pass.")

# 4. Cauchy mixture diagnostic, independent change of variable x=sqrt(z)t.
mp.mp.dps=40
b=mp.mpf('1.7')
for z0 in (mp.mpf(100),mp.mpf(400),mp.mpf(1600),mp.mpf(6400)):
    integ=mp.sqrt(2/mp.pi)*mp.quad(lambda x:mp.exp(-z0*(mp.cosh(x/mp.sqrt(z0))-1)-b*x/mp.sqrt(z0)), [0,2,5,12])
    residual=mp.sqrt(z0)*(1-integ)
    # Uniform second-order remainder follows analytically in MODULAR-IMPLICATIONS.
    assert abs(residual-b*mp.sqrt(2/mp.pi))<mp.mpf('3')/mp.sqrt(z0)
print("Cauchy spectral half-order coefficient passes scaled independent quadrature.")
