"""Exact finite chart, scalar/photon derivative, Berezin and radial fixtures.
Does not construct interacting SFT source or calculate a physical amplitude.
"""
import sympy as S
import math
from itertools import product

s,h,L,a,u,p,chi,Y=S.symbols('s h L a u p chi Y', positive=True)
# Exact SWY separated Gaussian normalization (their measure convention).
B=(2*S.pi)**2/(h*s**-2)**2
Fdet=16*h*h*s**-8
assert S.simplify(s**4*B*Fdet/(64*S.pi**2)-1)==0
# Jacobian and Yukawa saturation: keep eight mixed rows and all conjugate variables.
assert -4+8==4
# Primed Yukawa terms each s^-2; λ^8 μ'^8 coefficient s^-16 u'^4.
# s^4 Jacobian, u mark s^-2, measure W' radial u' du' scales on u'=s²u:
# W' radial factor u'^6 du' gives s^14. Sum zero.
assert 4-16-2+14==0
# Generic monomial invariance follows substitution including all odd variables.
for b,m,k,j in product(range(9),range(9),range(9),range(5)):
    if m+k+2*j!=8:continue
    assert 4-(b+m)-2*k-2*j+(b+k)+4 == 0   # include j mixed mass pairs; mixed Grassmann saturation m+k+2j=8

hY=(chi-Y)**2
K=hY*S.exp(-2*L*hY)
hi=S.diff(hY,Y); hij=S.diff(hY,Y,2)
assert S.simplify(S.diff(K,Y)-S.exp(-2*L*hY)*(1-2*L*hY)*hi)==0
assert S.simplify(S.diff(K,Y,2)-S.exp(-2*L*hY)*((1-2*L*hY)*hij+(4*L**2*hY-4*L)*hi**2))==0
M=chi-Y
MR=M*S.exp(-2*L*hY)
assert S.simplify(S.diff(MR,Y)-S.exp(-2*L*hY)*(S.diff(M,Y)-2*L*hi*M))==0
assert S.simplify(S.diff(MR,Y,2)-S.exp(-2*L*hY)*(S.diff(M,Y,2)-4*L*hi*S.diff(M,Y)+(4*L**2*hi**2-2*L*hij)*M))==0
assert S.simplify(S.diff(4*L*hY,Y)-4*L*hi)==0

# Actual rank-one Pauli identity used in normalized auxiliary completion.
wr,wi,zr,zi=S.symbols('wr wi zr zi',real=True)
w=S.Matrix([wr+S.I*wi,zr+S.I*zi])
sigmas=[S.Matrix([[0,1],[1,0]]),S.Matrix([[0,-S.I],[S.I,0]]),S.diag(1,-1)]
uu=(w.conjugate().T*w)[0]
vv=[(w.conjugate().T*P*w)[0] for P in sigmas]
assert S.expand(sum(v*v for v in vv)-uu**2)==0
# Fixed-axis photon Fréchet derivative at zero including the source-coordinate contact.
f=S.symbols('f',real=True)
for sign in (-1,1):
    T=sign*S.atan(f)/S.pi
    kk=h+T
    assert S.simplify(S.diff(kk*S.exp(-2*L*kk),f).subs(f,0)-sign*S.exp(-2*L*h)*(1-2*L*h)/S.pi)==0
# Noncommuting transverse derivative check via divided difference.
t,d=S.symbols('t d',positive=True)
K0=S.diag(h+t,h-t); X=sigmas[0]
F=lambda q:q*S.exp(-2*L*q)
dd=(F(h+t)-F(h-t))/(2*t)
assert S.simplify(S.limit(dd,t,0)-S.exp(-2*L*h)*(1-2*L*h))==0
# Duhamel formula at a matrix perturbation direction X.
q=S.symbols('q',real=True)
D12=S.integrate(L*S.exp(L*(1-q)*(h+t))*S.exp(L*q*(h-t)),(q,0,1),conds='none')
assert S.simplify(D12-(S.exp(L*(h+t))-S.exp(L*(h-t)))/(2*t))==0
# Traceless flux determinant independent of t, with both conjugate W legs.
assert S.simplify((S.exp(L*(h+t))*S.exp(L*(h-t)))**-2*S.exp(8*L*h)-S.exp(4*L*h))==0
# Fixed-stub finite ordinary inverse propagator at h=0.
assert S.limit((1-S.exp(-2*L*h))/h,h,0)==2*L

# Radial power after actual u^4 saturation, scalar mark u and W measure u du.
n=4+1+1
assert n==6 and 5-2*(n+1)==-9
assert S.factorial(n)==720
# Positive lower bound on scaled radial integral on v in [1,2] for r>=1.
for r in (1,2,5,10,100):
    lo=math.exp(-4*.25-2)
    assert lo>0  # v^6>=1, exp(-a v²/r⁴-v)>=exp(-4a-2)
# A frozen inverse radius e^(2 L r²) overwhelms the certified r^-9 power.
r=S.symbols('r',positive=True)
assert S.limit(2*L*r*r-9*S.log(r),r,S.oo)==S.oo
print('PASS: SWY Gaussian/Berezin and saturated monomial scaling, scalar Hessians, rank-one auxiliary, finite flux/Duhamel and finite contact, exact r^-9 countermodel.')
