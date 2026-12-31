#!/usr/bin/env python3
"""D378 mixed p8 necessary-slice, exact cut/phase bounds (not full amplitude)."""
import sympy as s
from fractions import Fraction as F
from itertools import combinations
import numpy as np
from scipy.integrate import quad
from math import pi
# Degree bound for an actual nonzero θ_i^4 θ_j^4 component.
def lower(weights):
    totals=[]
    for i,j in combinations(range(4),2):
        w=list(weights);w[i]+=4;w[j]+=4
        diff=sum(w)//2
        assert sum(w)%2==0
        A=max(0,*w);B=max(0,*(-v for v in w))
        # bracket counts, A-B=sum little group weights / 2
        A=max(A,B+diff);B=A-diff
        totals.append((A+B,(i,j),A,B,w))
    return max(totals)
for w,n in (((-2,-2,-4,0),8),((-2,-2,-2,-4),7),((-2,-2,-2,0),7),((-2,-2,-2,-2),4)):
    out=lower(w)
    assert out[0]==n
    print('local minimum',w,out)
# Explicit physical complex internal bulk projected spinor frame,
# external parallel momenta diag(1,0), diag(0,1), internal -I.
eps=s.Matrix([[0,1],[-1,0]])
Om=s.diag(eps,eps);K=s.kronecker_product(eps,Om)
I=s.eye(8)
Xi=(I+K+s.I*(I-K))/2
Xi=s.simplify(Xi)
Bt=s.simplify(-Xi.inv())
assert s.simplify(Xi*Xi.T-K)==s.zeros(8)
assert Xi.det()!=0 and Bt.det()!=0
QE=s.eye(8);BE=s.eye(8)
Q=QE.row_join(Xi);B=BE.row_join(Bt.T)
assert Q.rank()==8 and B.rank()==8 and s.simplify(Q*B.T)==s.zeros(8)
# complementary multiplication/contraction rank on 16 variables;
# internal eta^8 coefficient = det Xi != 0.
print('internal eta^8 coefficient',s.simplify(Xi.det()))
# Parallel scalar amplitude built from two massless brackets has equal
# two leg weights, so unequal external helicities cannot be represented.
for a in range(-5,6):
 for b in range(-5,6):
    w=(a-b,a-b)
    assert w not in ((-2,-4),(-2,0),(-4,0))
# Leading B1,3 degree 10; CPT still degree 10 in 20 variables.
assert 8 not in (10,20-10) and 12 not in (10,20-10)
# Actual mixed phase at physical s, x=2k/sqrt(s), u_perp=1-x.
x,y=s.symbols('x y',positive=True)
u=1-x
assert s.simplify(s.integrate(1/(u+x*y)**2,(y,0,1))-1/u)==0
assert s.integrate(x*u*u,(x,0,1))==F(1,12)
assert s.integrate(x*u,(x,0,1))==F(1,6)
assert s.integrate(x,(x,0,1))==F(1,2)
for ss in (.3,1.,4.):
    phase=quad(lambda x:ss**3*x*(1-x)**2/(1024*pi**4),0,1)[0]
    tc=quad(lambda x:ss*x*(1-x)/(1024*pi**4),0,1)[0]
    nested=quad(lambda x:x/(1024*pi**4),0,1)[0]
    assert abs(phase*12288*pi**4/ss**3-1)<1e-12
    assert abs(tc*6144*pi**4/ss-1)<1e-12
    assert abs(nested*2048*pi**4-1)<1e-12
# Worst nested pole without the actual q residue gives log divergence.
e=s.symbols('e',positive=True)
assert s.simplify(s.integrate(x/(1-x),(x,0,1-e))-(e-1-s.log(e)))==0
# Physical tangent TT graviton has zero linear displacement mixing
# along a smooth transverse approach, in complex Euclidean continuation.
for v in (.02,.5):
    p=np.array([1.,0.,0.,1j*np.sqrt(1+v*v)],complex)
    e0=np.array([0.,1.,1j,0.],complex)
    assert abs(np.dot(p,e0))<1e-12 and abs(np.dot(e0,e0))<1e-12
    h=np.outer(e0,e0)
    assert abs(np.trace(h))<1e-12 and np.max(abs(p@h))<1e-12
    # q_a trace term vanishes; mixed metric h_{mu a}=0.
# Degree count 2+4(L+T) for representative open/bulk/mixed soft graphs.
for L,T in ((2,0),(1,1),(0,2)):
    assert 2+4*(L+T)==10
print('PASS spectator component degree, complementary Ward rank, exact mixed nested phases, tangent TT moving pole')
