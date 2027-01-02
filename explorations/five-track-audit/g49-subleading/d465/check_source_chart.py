"""Exact weighted local change and six-position Jacobian model, not a string coefficient."""
import sympy as S
from fractions import Fraction as F
from itertools import product
# Raw fields at θ=0: boson χ,W weight1, fermion λ,M weight3/2, aux t weight2.
weights=(F(1),F(1),F(3,2),F(3,2),F(2))
for deg in product(range(4),repeat=5):
    if not 2<=sum(deg)<=3:continue
    w=sum(a*b for a,b in zip(deg,weights)); odd=(deg[2]+deg[3])%2
    if not odd: assert w>1
    else: assert w>F(3,2)
    if w==2:
        assert not odd and not deg[4]  # same weight aux only boson bilinear
# Leading raw action weights C_D epsilon^-4 times each weight4.
assert 2*weights[0]+2*weights[1]==4
assert 4*weights[1]==4
assert weights[0]+2*weights[3]==4
assert weights[2]+weights[3]+weights[1]==4
assert 2*weights[4]==weights[4]+2*weights[1]==4
# exact s(ε) linear derivative in δ=ε², six-position Gaussian Jacobian.
d,k,u,c,R=S.symbols('d k u c R',positive=True)
s=1+k*d*u
ratio=s**(-6)*S.exp(-u*R**2/s**2+u*R**2)
assert S.simplify(S.diff(ratio,d).subs(d,0)-k*(2*u*u*R*R-6*u))==0
assert S.simplify(S.diff(S.exp(-u*R**2/s**2+u*R**2),d).subs(d,0)-2*k*u*u*R*R)==0
# Normal integration conditional u: radial6 Gaussian E R²=3/u
I0=S.integrate(R**5*S.exp(-u*R**2),(R,0,S.oo))
I2=S.integrate(R**7*S.exp(-u*R**2),(R,0,S.oo))
assert S.simplify(I2/I0-3/u)==0
assert S.simplify(2*u*u*I2-6*u*I0)==0
# Exact u^4 saturation times d^4w and d^6rho gives u² radial.
Z=S.integrate(u**2*S.exp(-c*u*u),(u,0,S.oo))
Z1=S.integrate(u**3*S.exp(-c*u*u),(u,0,S.oo))
assert S.simplify(Z1/Z-2/(S.sqrt(S.pi)*S.sqrt(c)))==0
assert S.simplify(6*k*Z1/Z-12*k/(S.sqrt(S.pi)*S.sqrt(c)))==0
# Exact one-component phase Gaussian; sixfold product cancels every s factor.
x,Q,eps=S.symbols('x Q eps',real=True)
sp=S.symbols('sp',positive=True)
# one-dimensional complete square algebra and known Gaussian transform
old=-u*x*x/sp**2+S.I*eps*Q*x/sp
comp=-u/sp**2*(x-S.I*eps*Q*sp/(2*u))**2-eps**2*Q**2/(4*u)
assert S.simplify(old-comp)==0
assert S.simplify(sp**(-6)*(sp*S.sqrt(S.pi/u))**6-(S.pi/u)**3)==0
print('raw weight, exact six-position Jacobian cancellation, omitted-jacobian +6k<u> and phase transform fixtures passed')
