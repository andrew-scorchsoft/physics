"""D368 joined disk: current charges, independent exterior normalisation,
and regulated ordinary singlet integral. NOT a full string-field BV check.
"""
from fractions import Fraction as F
from itertools import product
import math
import mpmath as mp
import sympy as sp

# Charge vectors (two tangent, three normal, phi). Cocycle-independent exponents.
q = F(1, 2)
normal = [v for v in product((-q, q), repeat=3)
          if v[0]*v[1]*v[2] == -q**3]
undotted = [(u, u)+n+(-q,) for u in (-q,q) for n in normal]
w = [(v,-v,0,0,0,-1) for v in (-q,q)]
def power(a,b):
    return sum(x*y for x,y in zip(a[:5], b[:5])) - a[5]*b[5]
assert {power(a,b) for a in undotted for b in w} == {-q}
assert set(power(a,b) for a in undotted for b in undotted) == {-1,0,1}
for a,b in product(undotted, repeat=2):
    if power(a,b)==-1:
        z=tuple(x+y for x,y in zip(a[:5],b[:5]))
        assert z[:2]==(0,0) and sum(abs(x) for x in z[2:])==1
        assert a[-1]+b[-1]==-1
print("current/w endpoint exponent -1/2; all current-current poles normal-vector simple poles")

# Exterior algebra in 8 theta variables. Use independent symbolic spinor columns.
# Order the variables by flavour, then the tangent index. Two 4-forms commute.
a,b,c,d=sp.symbols("a b c d")
def mul(P,Q):
    R={}
    for i,x in P.items():
        for j,y in Q.items():
            if i&j: continue
            parity=sum((j&((1<<k)-1)).bit_count() for k in range(8) if i>>k&1)
            R[i|j]=R.get(i|j,0)+(-1)**parity*x*y
    return {m:sp.expand(z) for m,z in R.items() if z}
def omega(a,b):
    P={0:1}
    for i in range(4):
        P=mul(P,{1<<(2*i):a,1<<(2*i+1):b})
    return P
P=mul(omega(a,b),omega(c,d))
assert P == mul(omega(c,d),omega(a,b))
assert sp.expand(P[255]-(a*d-b*c)**4)==0
assert mul(omega(a,b),omega(a,b))=={}
print("theta top product = determinant^4; no extra multinomial factor")

# Nondegenerate complex Euclidean polarizations E=0 and C nonzero.
I=sp.I
k,p,e,f=map(sp.Matrix,[(1,I,0,0),(1,-I,0,0),(1,I,1,-I),(-1,I,1,I)])
assert k.dot(k)==p.dot(p)==k.dot(e)==p.dot(f)==e.dot(f)==0
D=(k.dot(p)*e.dot(f)-k.dot(f)*p.dot(e))
assert D==4
def wedge(a,b):
    return a*b.T-b*a.T
def anti(F):
    for i in range(4):
        for j in range(4):
            dual=sum(sp.LeviCivita(i,j,m,n)*F[m,n]/2 for m in range(4) for n in range(4))
            if sp.simplify(dual+F[i,j])!=0: return False
    return True
assert anti(wedge(k,e)) and anti(wedge(p,f))
print("physical E=0, D=4, active singlet C=-2")

# Ordinary spin/oscillator singlet factor after selecting E=0 and stripping C.
# Variable x = u^2, Q=(1-u)/(1+u); regulate common pole independently of h.
# F(h,s) = int_0^1 2 u^(2h-1)(Q^s-1) du.
mp.mp.dps=55
def finite_quadrature(h,s):
    h,s=mp.mpf(h),mp.mpf(s)
    def fn(u):
        if not (0<u<1): return mp.mpf(0)
        return 2*u**(2*h-1)*mp.expm1(s*(mp.log1p(-u)-mp.log1p(u)))
    return mp.quad(fn,[0,mp.mpf("0.01"),mp.mpf("0.5"),mp.mpf("0.99"),1])
def finite_hyper(h,s):
    h,s=mp.mpf(h),mp.mpf(s)
    return 2*mp.beta(2*h,1+s)*mp.hyp2f1(s,2*h,1+s+2*h,-1)-1/h
for h,s in [("0.125","0.4"),("0.02","0.03"),("0.0001","-0.125")]:
    a,b=finite_quadrature(h,s),finite_hyper(h,s)
    assert abs(a-b)<mp.mpf("1e-39"), (a,b)
for s in ["-0.125","0.01","0.4"]:
    s=mp.mpf(s)
    a=finite_quadrature(0,s)
    b=2*(mp.digamma(mp.mpf("0.5"))-mp.digamma((1+s)/2))
    assert abs(a-b)<mp.mpf("1e-39"), (a,b)
for h in ["0","0.000001","0.25"]:
    assert finite_quadrature(h,0)==0
# Differentiate integrands, compare exact odd-mode sums.
def mixed_integrand(u):
    if not 0<u<1:return mp.mpf(0)
    return 4/u*mp.log(u)*(mp.log1p(-u)-mp.log1p(u))
assert abs(mp.quad(mixed_integrand,[0,.01,.5,.99,1])-7*mp.zeta(3))<mp.mpf("1e-45")
assert abs(mp.diff(lambda s:2*(mp.digamma(mp.mpf("0.5"))-mp.digamma((1+s)/2)),0)+mp.pi**2/2)<mp.mpf("1e-48")
print("pole-subtracted integral F(h,0)=0; d_s=-pi^2/2; d_h d_s=7 zeta(3)")

# A shared stub normalization after whole pole subtraction.
# As in SWY B.5 / D355 unequal stubs: compact lower cutoff b, x(q)=kappa q+...
for kappa,cut in [(mp.mpf("0.35"),mp.mpf("0.12")),(mp.mpf(2),mp.mpf("0.18"))]:
    h=mp.mpf("1e-12")
    val=(kappa**h*cut**h-kappa**(2*h))/h-mp.log(cut)
    assert abs(val+mp.log(kappa))<mp.mpf("1e-10")
print("common whole mixed-pole subtraction gives -log(kappa) in all mapped rows")
