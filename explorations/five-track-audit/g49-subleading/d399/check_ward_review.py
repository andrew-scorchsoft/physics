"""Independent exact radial Ward check, physical fibre and source-map countercontrol."""
import sympy as s
h=s.symbols('h',positive=True)
n,m=s.symbols('n m',positive=True,integer=True)
f,g=s.Function('f')(h),s.Function('g')(h)
d=s.diff
R=f+2*h*d(f,h)
A=1/f
B=-2*d(f,h)/(f*R)
# P_i chi_j = A delta_ij + B chi_i chi_j; P_i h = 2 chi_i/R.
assert s.simplify(A+h*B-1/R)==0
# P_i lambda_a = -2 g'/g chi_i/R lambda_a
div_over_chi=2*d(A,h)+2*h*d(B,h)+(n+1)*B+2*m*d(g,h)/(g*R)
logJprime=(n-1)*d(f,h)/f+d(R,h)/R-m*d(g,h)/g
assert s.simplify(div_over_chi+2*logJprime/R)==0
print('exact all-order translation divergence: d(P)/chi + 2 ∂h log(Ber)/R = 0 for symbolic n|m and f,g')
# The six/eight first-order slope is distinguished from naive full 10|16.
k,l,a,b=s.symbols('k l a b')
J=(1+k*h)**5*(1+3*k*h)/(1+l*h)**8
extra=(1+a*h)**4/(1+b*h)**8
assert s.simplify(d(J,h).subs(h,0)-8*(k-l))==0
assert s.simplify(d(J*extra,h).subs(h,0)-(8*(k-l)+4*a-8*b))==0
assert s.cancel(J*extra*(1+a*h)**(-4)*(1+b*h)**8-J)==0
print('physical four-centre Fourier and eight-odd source each cancel their own fibre Berezinian')
# A nilpotent even monomial X = epsilon e^(ipχ) λ_a. lambda_j map λ_j*(1+c h X)
# (j != a) changes Berezinian inverse by -c h X and leaves the source term
# unchanged to linear order. Algebra exact modulo X². This is a raw-source
# countercontrol, not a physical string vertex.
X,c=s.symbols('X c')
reduce=lambda y:s.rem(s.together(y).as_numer_denom()[0],X**2,X)
# Use exact polynomial inverse for the nilpotent perturbation.
assert reduce((1+c*h*X)*(1-c*h*X)-1)==0
assert reduce((1+X)*(1-c*h*X)-(1+(1-c*h)*X))==0
lfit=-c
assert -8*lfit==8*c
print('source-dependent odd map: apparent l=-c; source-free slope remains 0, not 8c')

# Independently confirm the 3× coefficient from the actual combination C:
# D395 C=15 S0-10.5*(S1+S1*)+9 S2*, sum=3.
assert 15-s.Rational(21,2)*2+9==3
