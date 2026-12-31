#!/usr/bin/env python3
"""D365 exact simultaneous soft open-leg currents with finite cancelled propagators."""
from itertools import product
import sympy as s
G=s.diag(-1,1,1,1); I=s.I; b=s.symbols('b',real=True); eps=s.symbols('eps',positive=True)
F=lambda p,e:p*e.T-e*p.T
def dual(f):
    return G*s.Matrix(4,4,lambda m,n:sum(s.LeviCivita(m,n,r,q)*f[r,q]/2 for r,q in product(range(4),repeat=2)))*G
def dot(a,b): return s.simplify((a.T*G*b)[0])
def J(f,l): return f*G*l
def emT(p,l,e):
    f=F(p,e)
    return (-b/s.sqrt(2)/dot(l,l)*(J(dual(f),l)-I*J(f,l))).applyfunc(s.cancel)
def emTT(p,l,e):
    # Two labelled T's: second field derivative of -δZ+iσΘ.
    f=F(p,e)
    return (-b*b/dot(l,l)*(J(f,l)+I*J(dual(f),l))).applyfunc(s.cancel)
# Fixed generic transverse hard current H(l)=K l; exact Ward l·H=0.
k=s.Matrix([1,0,0,1]); ebase=s.Matrix([0,1,I,0])/s.sqrt(2)
K=F(s.Matrix([0,1,0,0]),s.Matrix([1,0,2,0]))
H=lambda l: K*G*l
pairs=[(s.Matrix([2,1,0,0]),s.Matrix([3,0,1,1])),(s.Matrix([3,1,1,-1]),s.Matrix([4,1,-2,1])),(s.Matrix([5,2,-1,1]),s.Matrix([2,-1,0,-1]))]
assert all(dot(q,q)<0 for pair in pairs for q in pair) # real null ten-completion possible
for sigma,e in [(1,ebase),(-1,s.conjugate(ebase))]:
    assert dual(F(k,e))==sigma*I*F(k,e)
    norm=dot(e,H(k)); assert norm!=0
    r=b*(sigma*I-I)/(2*s.sqrt(2))
    for q,a in pairs:
        l1=k+eps*q; l2=k+eps*(q+a); l1b=k+eps*a
        assert dot(H(l2),l2)==0
        one=emT(k,l1,e)
        assert dot(one,l1)==0
        one_soft=s.simplify(s.limit(dot(one,H(l1)),eps,0)/norm)
        two=emT(l1,l2,one)
        two_b=emT(l1b,l2,emT(k,l1b,e))
        res1=s.simplify(s.limit(dot(two,H(l2)),eps,0)/norm)
        res2=s.simplify(s.limit(dot(two_b,H(l2)),eps,0)/norm)
        direct=s.simplify(s.limit(dot(emTT(k,l2,e),H(l2)),eps,0)/norm)
        assert one_soft==r and s.simplify(res1-r*r)==0 and s.simplify(res2-r*r)==0
        assert s.simplify(direct+res1+res2)==0
        if sigma==-1: assert direct==b*b
        print('helicity',sigma,'one',one_soft,'ordered double',res1,'quadratic TT',direct)
# Classical local hard canonical normalization: Z² times physical neutral coefficient.
T=s.symbols('T');Z=1+I*b*T/s.sqrt(2)-b*b*T*T/2;r=-I*b/s.sqrt(2)
P=s.series(Z**2*(1+r*T)**2,T,0,3).removeO().expand()
assert P==1
print('all same-leg finite terms and distinct-leg + hard-normalization terms cancel')
# Bulk scalar merging: target metric in Φ,A has zero same-T contraction.
Tu=s.Matrix([-I,1])/s.sqrt(2); Bu=s.Matrix([I,1])/s.sqrt(2)
assert (Tu.T*Tu)[0]==0 and (Tu.T*Bu)[0]==1
# For arbitrary 10D momenta their leading TT stress/graviton source vanishes.
p=s.Matrix(s.symbols('p0:10'));q=s.Matrix(s.symbols('q0:10'));G10=s.diag(-1,*([1]*9))
stress=(p*q.T+q*p.T-G10*(p.T*G10*q)[0])*(Tu.T*Tu)[0]
assert stress==s.zeros(10)
print('same-chirality TT graviton cubic vanishes before propagator')
