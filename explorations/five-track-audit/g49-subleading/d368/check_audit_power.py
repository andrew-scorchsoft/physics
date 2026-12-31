"""Independent checks of POWER-COUNT (no import of original script)."""
import math
import sympy as S
import mpmath as mp
from fractions import Fraction
from math import isqrt, factorial

# Independent coefficient derivation: expand Q(r+x) in x and extract x^4,
# instead of iterating the derivative operator used in check_power_count.py.
r,H,z=S.symbols('r H z')
k=4
poly=S.expand(sum(S.binomial(9,i)*r**(9-i)*
                  (-2)**j/S.factorial(j)*(-4*r-H)**l/S.factorial(l)
                  for i in range(5) for j in range(3) for l in range(5)
                  if i+2*j+l==4)*S.factorial(4)/r**5)
terms=S.Poly(poly,r,H).terms()
assert len(terms)==15
assert all((i+j)%2==0 and i>=0 and j>=0 for (i,j),val in terms)
# Use original variable substitution explicitly. Lowest Laurent power verified to be g^-1.
exponents=[Fraction(i-j-2,2) for (i,j),val in terms]
assert all(e.denominator==1 for e in exponents)
print("independent Taylor coefficient P:",poly)
print("microscopic Laurent powers:",sorted(set(exponents)))
# Each term's maximum is bounded using x^a exp(-x^2) <= (a/2e)^(a/2).
def peak(k):
    return (k/(2*math.e))**(k/2) if k else 1.0
bound=sum(abs(float(a))*peak(i)*peak(j+3) for (i,j),a in terms)
assert bound>0
# Certify strict 9600 ceiling rationally, rather than trusting floating point.
elow=sum(Fraction(1,factorial(k)) for k in range(10))  # exact e lower bound
def upper_peak(k):
    if not k:return Fraction(1)
    y=(Fraction(k)/(2*elow))**k
    sc=10**8
    return Fraction(isqrt(y.numerator*sc**2//y.denominator)+1,sc)
rigorous=sum(abs(int(a))*upper_peak(i)*upper_peak(j+3) for (i,j),a in terms)
assert rigorous<9600
print("explicit rational global bound for |delta_t/t| < ",float(rigorous),"< 9600")

# Positive hard coefficient reduced to one polar/angular integral.
mp.mp.dps=65
cang=24*mp.gamma(8)/(64*mp.gamma(mp.mpf(7)/2))*mp.quad(
    lambda z: z**5/(1+z*z+z/mp.sqrt(2))**8,[0,1,mp.inf])
# Independent exact rational-antiderivative reduction to one arctangent.
# Substitute u=z+b, b=1/(2 sqrt(2)), d²=7/8. Integrate (u-b)^5/(u²+d²)^8.
b=1/(2*S.sqrt(2)); d2=S.Rational(7,8)
I={1:S.atan(S.sqrt(7))/S.sqrt(d2)}
for p in range(2,9):
    I[p]=S.simplify(((2*p-3)*I[p-1]-b/(b*b+d2)**(p-1))/(2*d2*(p-1)))
def J(j):
    if j%2==0: # substitute u^2=(u²+d²)-d²; even powers
        k=j//2
        return sum(S.binomial(k,l)*(-d2)**(k-l)*I[8-l] for l in range(k+1))
    # odd: v=u²+d², lower endpoint exactly 1.
    k=(j-1)//2
    return sum(S.binomial(k,l)*(-d2)**(k-l)*S.Rational(1,2*(7-l))
               for l in range(k+1))
A=S.simplify(sum(S.binomial(5,j)*(-b)**(5-j)*J(j) for j in range(6)))
C=S.simplify(24*S.gamma(8)/(64*S.gamma(S.Rational(7,2)))*A)
print("exact C:",C)
cex=mp.mpf(str(C.evalf(62)))
assert abs(cex-cang)<mp.mpf('1e-59')
print("polar quadrature / analytic primitive:",mp.nstr(cang,55))
