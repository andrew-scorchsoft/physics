"""Exact geometric Euler, sewing, OPE-charge and enhanced-defect diagnostics.
No actual BCC or vertical PCO correlator is evaluated.
"""
from fractions import Fraction as F
from itertools import product
import sympy as s


def chi(g, b):
    return 2 - 2*g - b


def grade(c, nc, no):
    return -F(c) + nc + F(no, 2)


# Independent doubled-genus and gluing calculations for the relative Euler number.
def e_doubled(g, b, nc, per_boundary):
    assert len(per_boundary) == b
    no = sum(per_boundary)
    # Each uncut circle has Euler 0; each cut circle consists of no intervals.
    glue_euler = sum(k if k else 0 for k in per_boundary)
    euler_from_glue = 2*(chi(g, b)-nc)-glue_euler
    G = 2*g+b-1
    euler_from_genus = 2 - 2*G - 2*nc - no
    assert euler_from_glue == euler_from_genus
    return -F(euler_from_genus, 2)


count = 0
for g,b,nc in product(range(3), range(1,4), range(5)):
    for per_boundary in product(range(4), repeat=b):
        assert e_doubled(g,b,nc,per_boundary) == grade(chi(g,b),nc,sum(per_boundary))
        count += 1
# Relative frame versus ordinary excised Euler: one semicircle + 2 corners.
assert -F(1,2) + F(1,4) + F(1,4) == 0
# Each open puncture changes a genuine circle into intervals (or adds one interval).
for k in range(5):
    assert e_doubled(1,1,1,[k+1])-e_doubled(1,1,1,[k]) == F(1,2)
# Canonical sewing grades add under closed and open gluing, including self-sewing.
# All operations are formal topological Euler bookkeeping, not correlator identities.
for c1,c2,nc1,nc2,no1,no2 in product(range(-3,3),range(-3,3),range(1,4),range(1,4),range(1,4),range(1,4)):
    assert grade(c1+c2-2,nc1+nc2-2,no1+no2)==grade(c1,nc1,no1)+grade(c2,nc2,no2)
    assert grade(c1+c2-1,nc1+nc2,no1+no2-2)==grade(c1,nc1,no1)+grade(c2,nc2,no2)
for c,nc,no in product(range(-3,3),range(2,5),range(2,5)):
    assert grade(c-2,nc-2,no)==grade(c,nc,no)
    assert grade(c-1,nc,no-2)==grade(c,nc,no)

rows=[(0,1,0,0,-1),(0,1,0,1,-F(1,2)),(0,1,0,2,0),(0,1,1,0,0),
      (0,1,0,3,F(1,2)),(0,1,0,6,2),(0,2,0,0,0),(0,2,0,2,1),(0,3,0,0,1)]
for g,b,nc,no,e in rows:
    assert grade(chi(g,b),nc,no)==e
    assert (e>0)==(2*g-2+b+nc+F(no,2)>0)
assert grade(chi(0,1),0,2)-F(2,2)==-1

# Local bosonized superghost residue is -a for exp(a phi). No full PCO sum.
a=s.symbols('a')
z,w=s.symbols('z w')
assert s.residue(-a/(z-w),z,w)==-a
assert s.residue(-a/(z-w),z,w).subs(a,1)==-1

# D379 enhanced row for a missed normalized scalar ∂Phi coefficient.
y=s.symbols('y',positive=True)
x,beta,de=s.symbols('x beta de')
Q=s.exp(2*s.pi*(s.I*x-y))
d=-de*beta/s.sqrt(y)
D=lambda f:y*s.diff(f,y)
err=s.simplify((2*d*D(Q)+(D(d)+d*d-d)*Q)/(Q*s.sqrt(y)))
E=s.limit(err,y,s.oo)
assert s.simplify(E-4*s.pi*de*beta)==0
assert s.simplify(E.subs(de,-s.Rational(1,2))+2*s.pi*beta)==0
print(f'{count} independent double/relative Euler checks; all sewing, stability, OPE-residue and enhanced-contact assertions PASS')
