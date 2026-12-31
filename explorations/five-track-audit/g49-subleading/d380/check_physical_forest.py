"""Exact bosonic Gaussian-sector identities and partial-stub artifact."""
import sympy as s
import mpmath as mp

Q,k,a,b=s.symbols('Q k a b', positive=True)
M=s.Matrix([[Q,Q],[Q,Q+1/k]])
G=s.Matrix([[1/Q+k,-k],[-k,k]])
assert s.simplify(M*G-s.eye(2))==s.zeros(2)
v=s.Matrix([1,1])
assert s.simplify((v.T*G*v)[0]-1/Q)==0
e1,e2=s.symbols('e1 e2')
partial=s.expand(1-e1-e2+e1*e2)
assert s.expand(partial-(1-e1)*(1-e2))==0
assert s.expand(partial.subs({e1:e1+1-e1,e2:e2+1-e2}))==0

# Gaussian heat identity through second derivative, independent univariate Taylor fixture
x=s.symbols('x')
S=x*x/2+x**4/7+x**6/11
z=s.exp(-S)
d1=s.diff(z,x,2)/(2*z)
d2=s.diff(z,x,4)/(4*z)
assert s.simplify(-d1-(s.diff(S,x,2)-s.diff(S,x)**2)/2)==0
H=s.diff(S,x,2)
rhs=s.diff(S,x,4)/4-s.diff(S,x)*s.diff(S,x,3)-H**2/2+s.diff(S,x)**2*H
assert s.simplify(-d2+d1**2-rhs)==0

# Actual Euclidean 4D Born-Infeld determinant expansion.
f=s.symbols('a:f')
T,z=s.symbols('T z', positive=True)
F=s.zeros(4)
j=0
for m in range(4):
    for n in range(m+1,4):
        F[m,n]=f[j]
        F[n,m]=-f[j]
        j+=1
I=2*sum(v*v for v in f)
P=4*(f[0]*f[5]-f[1]*f[4]+f[2]*f[3])
assert s.expand((s.eye(4)+z*F).det()-(1+z*z*I/2+z**4*P**2/16))==0
expr=s.series(s.sqrt(1+z*z*I/2+z**4*P**2/16),z,0,8).removeO().expand()
S4=(-I**2+P**2)/32
S6=(I**3-I*P**2)/128
assert s.expand(expr.coeff(z,4)-S4)==0
assert s.expand(expr.coeff(z,6)-S6)==0
lap6=s.expand(sum(s.diff(S6,v,2) for v in f))
assert s.expand(lap6-(13*I**2-7*P**2)/16)==0

# Strip derivative by exact proper-length integration.
u=s.symbols('u', positive=True)
for n in (0,1,2):
    derivative=s.integrate(-n*u/(u+n)**3,(u,1,s.oo)) if n else 0
    expected=-s.Rational(n*(n+2),2*(n+1)**2)
    assert derivative==expected
d=lambda n: -s.Rational(n*(n+2),2*(n+1)**2)
assert d(0)-2*d(1)+d(2)==s.Rational(11,36)

# Independent radial Taylor check with the *actual* K_L(Q) and L0=1, K0=1.
# q=x^2, scaled after l=x/sqrt(R). For rotational h(q), (1/8)Δ h
# is h'(q)+q h''(q)/2, the coefficient of |y|^2 in the angle average.
# K(z/R) = 2 integral_1^infty (t-1)/t^3 exp(-t z/R) dt
#         = 2(E2(z/R)-E3(z/R)).
# Rather than differentiate E_n near q=0, integrate by parts twice.
# h(0)=0, h'(0)=0, boundary infinity zero, then
# ∫_0∞ exp(-q) [h'+q h''/2] dq = ∫_0∞ q exp(-q) h/2 dq.
# The radial measure is dq/(16 pi^2) so result in units (4 pi)^-2.
mp.mp.dps=35
for R in [1,10,100,1000,10000]:
    def func(q):
        k=2*(mp.expint(2,q/R)-mp.expint(3,q/R))
        return q*mp.exp(-q)*k*(-mp.expm1(-q))**2/2
    result=mp.quad(func,[0,1,mp.inf])
    print("R=",R,"actual K kernel normalized derivative",mp.nstr(result,17))
assert abs(result-mp.mpf(11)/36)<mp.mpf('0.002')
print("All exact bosonic forest checks passed; not a full string amplitude.")
