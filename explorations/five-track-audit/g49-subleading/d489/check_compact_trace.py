"""Exact endpoint kernels, extracted parity and transported normal/translation rows."""
import sympy as S
y,t,C,u,bump=S.symbols('y t C u bump',positive=True)
I=y/(y-1)**2
H=(S.sqrt(y)+1/S.sqrt(y))/2
# The Wbar PCO moves from test at 0 or infinity; W1 has ghost branch.
# η(1)ξ difference, superghost 0-y factor, bc y, and twist/spin mixed pole
# cancellation. s denotes the SO4 spin-charge inner product.
for spin in (S.Rational(-1,2),S.S(0),S.Rational(1,2)):
    eta0=1/(1-y)-1
    etainf=1/(1-y)
    # eta0 = y/(1-y); same final K for either tester coordinate.
    K0=S.simplify(y* y**S.Rational(-3,2)*eta0*y**(-spin))
    Kinf=S.simplify(y* y**S.Rational(-1,2)*etainf*y**(-spin))
    K=y**(S.Rational(1,2)-spin)/(1-y)
    assert S.simplify(K0-K)==0 and S.simplify(Kinf-K)==0
    expected=H*I if spin==0 else I
    assert S.simplify(y*S.diff(K,y)-expected)==0
# Prefer positive potentials P=-K, P'=-I×H or -I as appropriate.
Ptheta=S.sqrt(y)/(y-1); Plambda=(y+1)/(2*(y-1))
assert S.simplify(y*S.diff(Ptheta,y)+H*I)==0
assert S.simplify(y*S.diff(Plambda,y)+I)==0
# In the full trace average over SO4 same/opposite chirality spin charges.
dotted=[(1,-1),(-1,1)]; undotted=[(1,1),(-1,-1)]
def inner(a,b):return S.Rational(sum(i*j for i,j in zip(a,b)),4)
assert {inner(a,b) for a in dotted for b in undotted}=={0}
assert {inner(a,b) for a in dotted for b in dotted}=={S.Rational(-1,2),S.Rational(1,2)}
# Raw BPZ regroup sign changes sign between test ends. Pulling odd
# R coordinate coefficient to the left changes sign between ends too.
sgn=lambda bits:(-1)**sum(bits)
raw=[-1,1]
extraction=[sgn([1,1,1]),sgn([])]
assert [a*b for a,b in zip(raw,extraction)]==[1,1]
per_endpoint=bump/2*S.Rational(1,4)
assert 2*per_endpoint==bump/4
# No extra half in physical MSV bracket. Raw asymmetric two-end trace
# vs physical canonical X0 tester, which has b0 image zero.
sperp,spar=S.symbols('s_perp s_par', real=True)
ns=6*sperp+4*spar
quartet=-2*sperp
assert S.simplify(ns+quartet-(4*sperp+4*spar))==0
asymmetric=-8*sperp-8*spar
assert S.simplify((ns+quartet+asymmetric)-( -4*sperp-4*spar))==0
# Normal chi Gaussian action changes with its map and cancels Jacobian.
k=S.symbols('k',positive=True)
a=S.symbols('a',positive=True)
one_gauss=S.sqrt(S.pi/(k*u*a*a))
assert S.simplify(a**6*one_gauss**6/(S.pi/(k*u))**3)==1
# Tangent translation distribution scale: determinant of L times δ(L^T K).
m1,m2,m3,m4=S.symbols('m1 m2 m3 m4',real=True)
L=S.diag(*[1+t*u*m for m in (m1,m2,m3,m4)])
J=S.diff(L.det(),t).subs(t,0)
inverse_delta=S.diff(1/L.det(),t).subs(t,0)
assert S.simplify(J+inverse_delta)==0
print('PASS two endpoint R potential kernels, extracted sign, canonical vs asymmetric trace weights, normal Gaussian and translation distribution')
