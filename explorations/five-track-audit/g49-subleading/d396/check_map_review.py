"""Independent D396 MAP-REVIEW checks; finite scalar/Hermitian algebra only."""
import sympy as s
import mpmath as mp
from itertools import product
from math import factorial
h,e,A,B,D,z,v=s.symbols('h e A B D z v',real=True)
x,y,zj=s.symbols('x y zj',real=True)
pauli=[s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1)]
J=x*pauli[0]+y*pauli[1]+zj*pauli[2]
norm=x*x+y*y+zj*zj
assert s.simplify(J*J-norm*s.eye(2))==s.zeros(2)
# Test the eigenvalue on both geometric poles, after rotating J onto one axis.
K=lambda p:h-p*e+A*h*h+B*h*p*e+D*e*e
assert s.factor(K(1).subs(h,e))==e**2*(A+B+D)
assert s.factor(K(-1).subs(h,-e))==e**2*(A+B+D)
# Positive fibre congruence; keep terms through quadratic absolute order.
q=s.symbols('q')
K0=h*s.eye(2)-J
U=s.eye(2)+(z*h*s.eye(2)+v*J)/2
congr=(s.eye(2)+q*(U-s.eye(2)))*(q*K0)*(s.eye(2)+q*(U-s.eye(2)))
cor=congr.applyfunc(lambda p:s.expand(p).coeff(q,2))
expected=z*h*h*s.eye(2)+(v-z)*h*J-v*norm*s.eye(2)
assert s.simplify(cor-expected)==s.zeros(2)
assert s.Matrix([[1,0],[-1,1],[0,-1]]).rank()==2
assert s.Matrix([[1,1,1]])*s.Matrix([[1,0],[-1,1],[0,-1]])==s.zeros(1,2)
# Theta factors cost zero; exhaustive broad LOWER bound, not full gauge-invariant census.
from fractions import Fraction as Q
minimum_disk=min(Q(1)-1+Q(M,2)+Q(-w,4)-Q(M-w,8)+Q(j,2)-Q(1,4)
                 for M in range(2,10,2) for w in range(M+1) for j in range(1,5))
minimum_ann=min(Q(1)+Q(M,2)+Q(-w,4)-Q(M-w,8)+Q(j,2)-Q(1,4)
                for M in range(0,10,2) for w in range(M+1) for j in range(1,5))
assert minimum_disk==Q(3,4) and minimum_ann==Q(5,4)
# Gaussian Yukawa block: det r for each flavour, r^4 for four independent flavours.
a,b,ab,bb,rr=s.symbols('a b ab bb rr')
Y=s.Matrix([[a,b],[-bb,ab]])
assert s.factor(Y.det())==a*ab+b*bb
assert s.factor(s.kronecker_product(s.eye(4),Y).det())==(a*ab+b*bb)**4
Z=s.symbols('Z',positive=True)
assert (Z**s.Rational(1,2))**4/(Z**2)==1
# After lambda^8 saturation, radial r^4 and sources J W scale as shown.
n=s.symbols('n',integer=True,nonnegative=True)
assert s.simplify(Z**(-2-4-2*n)*Z**(2*n))==Z**(-6)
assert s.simplify(Z**(-6)*(Z**s.Rational(3,4))**8)==1
u=s.symbols('u')
assert s.diff((1+u*h)**(-6),h).subs(h,0)==-6*u
assert (15-21+9)*(-6*u)==-18*u
# Independent normalized oscillator positivity: spectral convolution coefficients
# of exp(+2h sum z^k/k) are nonnegative, first excited value positive.
hh=s.Rational(1,5); t=s.symbols('t')
N=8
coefs=s.series(s.exp(2*hh*sum(t**k/k for k in range(1,N+1))),t,0,N+1).removeO()
assert all(coefs.expand().coeff(t,k)>0 for k in range(N+1))
assert s.series((1-t)**(2*hh),t,0,2).removeO().expand().coeff(t,1)==-2*hh
# Compare logarithmic gamma series for a common scaling parameter s0.
s0=s.symbols('s0')
a0=h-e
for sg in (-1,1):
    # K/a = Gamma(1+a+sg*2h) / (Gamma(1+a)Gamma(1+sg*2h)).
    f=lambda x:-s.EulerGamma*x+s.zeta(2)*x*x/2
    dg=s.expand(f(s0*(a0+sg*2*h))-f(s0*a0)-f(s0*sg*2*h))
    assert s.simplify(dg-s0**2*sg*s.pi**2*h*a0/3)==0
# Independent positive term series vs beta integral.
mp.mp.dps=40
hh=mp.mpf('0.2'); aa=mp.mpf('0.15')
exact=mp.beta(aa,1-2*hh)
# coefficients satisfy c_n/c_{n-1}=(2h+n-1)/n.
c=mp.mpf(1); partial=1/aa
for j in range(1,10000):
    c*= (2*hh+j-1)/j
    partial+=c/(aa+j)
assert partial<exact
assert (exact-partial)/exact<mp.mpf('.0005')
plus=mp.beta(aa,1+2*hh)
assert plus<1/aa<exact
print('Spectral plane, raw photon-map lower bounds, source saturation and positive DD matter distinction PASS.')
print('h,e=',hh,hh-aa,'K+ and K− =',1/plus,1/exact,'positive spectral integral partial=',partial)
