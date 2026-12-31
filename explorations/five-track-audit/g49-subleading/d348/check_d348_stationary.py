"""Mathematical control only; does not model the string measure."""
import sympy as s
import math
from scipy.integrate import quad
from scipy.special import gamma
x=s.symbols("x", positive=True)
for n in range(3):
    P=x**(n+1)-2*n*x**n
    if n:
        P+=s.Rational(n*(2*n+1),2)*x**(n-1)
    assert s.diff(P,x,3)==([0,0,6][n])

# For Q^k, expand powers of x, -j.W and j^2/4.  The coefficient
# of j^(2n) has angular mean (r j cos)^even/(2m+1)!.
for k in range(1,6):
    for n in range(3):
        P=0
        for b in range(k+1):  # power of -j.W
            for c in range(k-b+1):  # power of j^2/4
                if b+2*c>2*n: continue
                a=k-b-c
                # coefficient after expanding exp(j.W)
                ratio=s.factorial(2*n)/(s.factorial(2*n-b-2*c))
                # angle average of cos^(2*n-2*c) changes by below
                ratio*=s.Rational(2*n+1,2*n-2*c+1)
                multi=s.factorial(k)/(s.factorial(a)*s.factorial(b)*s.factorial(c))
                P+=multi*(-1)**b*s.Rational(1,4)**c*ratio*x**(n+a-c)
        P=s.expand(P)
        assert P.as_poly(x).degree()==n+k and P.as_poly(x).LC()==1
        assert s.diff(P,x,k+2)==(0 if n<2 else s.factorial(k+2))

# Smooth bump and third derivative: phi(x)=c exp(-1/((x-1)(2-x))).
# Numerical comparison is independent of integration-by-parts logic:
# use direct high-accuracy mpmath differentiation of the bump to evaluate
# insertion and source/angular coefficients, vs expected exact values.
import mpmath as mp
mp.mp.dps=40
def raw(x):
    if x<=1 or x>=2: return mp.mpf('0')
    return mp.exp(-1/((x-1)*(2-x)))
norm=mp.quad(raw,[1,1.5,2])
def phi3(x):
    return mp.diff(raw,x,3)/norm

for n in range(3):
    def integrand(x):
        # form angular source coefficients independently as three terms
        w=x**n/mp.factorial(2*n+1)
        A=x*w
        if n:
            B=-x**n/mp.factorial(2*n-1)/(2*n+1)
            C=x**(n-1)/(4*mp.factorial(2*n-1))
        else: B=C=0
        lead=mp.factorial(2*n+1)/mp.gamma(n+2)
        return lead*phi3(x)*(A+B+C)
    result=mp.quad(integrand,[1,1.1,1.4,1.6,1.9,2])
    assert abs(result-([0,0,-1][n]))<mp.mpf('1e-12'),(n,result)
    print('normalised shift', n, mp.nstr(result,12))
print('stationary-envelope controls passed')

# Rational stationary-invisible control: beta polynomial exact weights.
def M(a,k):
    return s.rf(a,k+1)/s.rf(a+3,k+1)
A=s.Matrix([[s.simplify(M(n+2,k)
      - (s.Rational(2*n,n+1)*M(n+1,k) if n else 0)
      + (s.Rational(2*n+1,2*(n+1))*M(n,k) if n else 0))
      for k in range(3)] for n in range(3)])
coeff=s.Matrix([s.Rational(39,133),-s.Rational(22,19),1])
assert A*coeff==s.Matrix([0,0,-s.Rational(1,2793)])
# Independent numerical gamma integration: direct x,z numerator
# with angular-taylor terms (no beta law in numerical calculation).
def P(v): return v*v-22*v/19+39/133
for n in range(3):
    def inner(x):
        poly=x-2*n+n*(2*n+1)/(2*x) if n else x
        f=lambda z: z*z*math.exp(-z)/2*(x/(x+z))*P(x/(x+z))
        return x**n*math.exp(-x)*poly*quad(f,0,math.inf,epsabs=2e-11)[0]/gamma(n+2)
    val=quad(inner,0,math.inf,epsabs=2e-10,limit=150)[0]
    assert abs(val-[0,0,-1/2793][n])<1e-9,(n,val)
    print('rational normalised shift',n,val)
# Four-dimensional angular factor: 2π² times radial integral.
for m in range(1,4):
    for rho,h in [(0.4,0.7),(0.001,0.0002),(5.1,1.9)]:
        ans=2*m*(m+1)*rho**m*quad(lambda p:p**3/(p*p+rho+h)**(m+2),0,math.inf,epsabs=1e-9)[0]
        assert abs(ans-(rho/(rho+h))**m)<1e-9,(m,rho,h,ans)
print('rational and continuum controls passed')

# Arbitrary separated-order suppression, with exact symbolic ratio.
m=s.symbols('m',integer=True,nonnegative=True)
def Ms(a,k):return s.Rational(a*(a+1)*(a+2),1)/((a+k+1)*(a+k+2)*(a+k+3))
AM=s.Matrix([[s.factor(Ms(n+2,k+m)
       -(s.Rational(2*n,n+1)*Ms(n+1,k+m) if n else 0)
       +(s.Rational(2*n+1,2*(n+1))*Ms(n,k+m) if n else 0))
       for k in range(3)] for n in range(3)])
Bm=(m+2)*(m+3)*(37*m*m+235*m+312)/((m+7)*(m+8)*(37*m*m+161*m+114))
Am=-2*(m+3)*(37*m*m+198*m+176)/((m+8)*(37*m*m+161*m+114))
out=8640*(11*m**3+79*m*m+126*m-16)/((m+4)*(m+5)*(m+6)*(m+7)**2*(m+8)**2*(m+9)*(37*m*m+161*m+114))
assert all(s.factor(z)==0 for z in AM*s.Matrix([Bm,Am,1])-s.Matrix([0,0,out]))
assert out.subs(m,1)==s.Rational(5,9828)
for M0 in range(1,8):
    assert out.subs(m,M0)>0
print('arbitrary separated-order masking passed')
