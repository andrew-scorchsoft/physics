"""Exact checks: evanescent compact UV subgraph toy; no M5 physical numerator."""
import sympy as s
import mpmath as mp
e=s.symbols('e')
a,b,g=s.symbols('a b g',positive=True)
U=s.Matrix([[a+b,b],[b,b+g]])
cov=U.inv()
assert s.simplify(cov[0,0]+cov[0,1]-g/U.det())==0
x=s.symbols('x')
u=x*(1-x)
assert s.integrate(u,(x,0,1))==s.Rational(1,6)
assert s.integrate(u**2,(x,0,1))==s.Rational(1,30)
assert s.integrate(x**2*u,(x,0,1))==s.Rational(1,20)
# Use rational gamma recurrence for first beta, analytic beta limit for second.
B1=6/((e-2)*(e-1)*e*(e+1))
B2=s.integrate(u**2,(x,0,1))  # exact limit of B(3−e,3−e)
bare=s.limit(-e/2*B1,e,0)*B2
phys=s.limit(-e*s.gamma(e-2),e,0)*B2
evan=s.limit(-e*s.gamma(e-1),e,0)*B2*(-1) # dimension shift of the external-μ pole
assert bare==-s.Rational(1,20)
assert phys==-s.Rational(1,60)
assert evan==-s.Rational(1,30) and bare-evan==phys
print("Gaussian, subgraph gamma poles, direct two-loop beta residue, forest subtraction: PASS")

# Regulator rational decompositions; M=m² and z=P²+M.
z,M=s.symbols('z M',positive=True)
k=z-M
decomp=s.expand((M*M+M*k/3+k*k/30)/z**3)
assert s.simplify(decomp-(1/(30*z)+4*M/(15*z**2)+7*M**2/(10*z**3)))==0
ostr=s.expand(k**3*(k*k+10*M*k+30*M**2)/z**6)
assert s.simplify(ostr-(1/z+sum(s.expand(ostr).coeff(M,j)*M**j for j in range(1,6))))==0
# Continuous angular average of two null-vector squares.
D=s.symbols('D',positive=True)
S=s.symbols('S')
average=16*2*(S/2)**2/(D*(D+2))
assert average.subs(D,4)==S**2/3
assert s.Rational(-1,60)*s.Rational(1,3)*144/64==-s.Rational(1,80)
assert s.Rational(-1,60)/64/4==-s.Rational(1,15360)
print("mass regulator/Taylor angular factors and coefficients: PASS")

# Independent Fourier check via single Poisson expression for E2.
mp.mp.dps=40
for y in (mp.mpf('1.2'),mp.mpf('2')):
    f=4*mp.pi**2 * mp.sqrt(y) * mp.besselk(mp.mpf('1.5'),2*mp.pi*y)
    # Ordinary unnormalised E_s coefficient: 4 π^s/Γ(s)√y k^(s−1/2) σ K.
    ref=2*mp.pi**2*mp.exp(-2*mp.pi*y)*(1+1/(2*mp.pi*y))
    assert mp.almosteq(f,ref)
    coef=-f/(15360*mp.pi**6)
    assert coef<0 and mp.almosteq(coef,-mp.exp(-2*mp.pi*y)*(1+1/(2*mp.pi*y))/(7680*mp.pi**4))
    print("charge one at y",y,"=",mp.nstr(coef,14))
print("Fourier residual: PASS")
