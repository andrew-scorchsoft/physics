"""Exact local identities only; not physical Ward/source or continuity tests."""
from fractions import Fraction as F
from itertools import product
import sympy as S

# Canonical conversion numerator for symmetric pure gauge.
k = S.Matrix(S.symbols('k0:4'))
r = S.Matrix(S.symbols('r0:2'))
a = S.Matrix(S.symbols('a0:4'))
b = S.Matrix(S.symbols('b0:2'))
eta = S.diag(-1,1,1,1)
h_tt = eta*k*(eta*a).T + eta*a*(eta*k).T
h_tn = eta*k*b.T + eta*a*r.T
C = r*S.trace(eta*h_tt)-2*h_tn.T*k
k2 = (k.T*eta*k)[0]
assert S.simplify(C+2*k2*b)==S.zeros(2,1)

# Four-ray equations rank determines relative normal slope without assuming it.
x,y,z,w,j=S.symbols('x y z w j'); c=S.symbols('c', nonzero=True)
# x=R(t,n), y=R(m,n), z=R(t,t), w=R(n,n), j=n.Jt.
equations=[x+y-c*j,x-y-c*j,z+w+2*x-c*j,z+w-2*x+c*j]
assert S.linsolve(equations,(x,y,z,w,j)) == {(0,0,-w,w,0)}

# Covariant reference f value and first invariant derivative.
s,s0,f0,f1=S.symbols('s s0 f0 f1')
c0=f0-f1*s0
ref=c0+f1*s
assert ref.subs(s,s0)==f0 and S.diff(ref,s).subs(s,s0)==f1

# Recoil normal scale has no imaginary branch for sufficiently small real q.
t=S.Matrix([1,0,0,0]); hard_t=S.Matrix([-2,0,0,0])
n=S.Matrix([1,0]); m=S.Matrix([0,1]); lam=S.symbols('lam', real=True)
normal_dir=S.Matrix([S.Rational(3,5), S.Rational(4,5)])
P_t=hard_t-lam*t; P_n=normal_dir*S.sqrt(-(P_t.T*eta*P_t)[0])
assert S.simplify((P_t.T*eta*P_t+P_n.T*P_n)[0])==0
for direction in (n,m,-n,-m):
    assert (t.T*eta*t+direction.T*direction)[0]==0
    # Real hard P=(-2,0,0,0; 2 normal_dir); avoid the moving bulk emission divisor.
    assert (hard_t.T*eta*t+2*normal_dir.T*direction)[0] != 0
    for photon in (S.Matrix([1,1,0,0]),S.Matrix([1,-1,0,0])):
        assert (photon.T*eta*photon)[0] == 0 and (photon.T*eta*t)[0] != 0

# Power budget min: external ordinary 8, χ* +4, at most two pure DD disks -4 each.
for canonical in (0,4):
    rmin=8+4-4-4+canonical; target=10+canonical
    assert rmin==4+canonical
    assert target-8-rmin+1==-1
    for r_exp,e,j in product(range(rmin,rmin+17),range(-22,5),range(8)):
        if 8+r_exp+e-1<=target:
            assert -7+e+j<=-1
            if j==0: assert -7+e<=-8
            assert 14+r_exp-j>target
print('pure-gauge numerator, four-ray uniqueness, reference/recoil and finite shell power fixtures passed')
