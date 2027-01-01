#!/usr/bin/env python3
"""Conditional collective-odd-frame diagnostics, not a string amplitude."""
import cmath
import math
import sympy as s

x,y,c=s.symbols("x y c", real=True)
# In components (dx,dy): Q=-dx/(2y), Phi=-ln y.
Q=s.Matrix([-1/(2*y),0])
Ttheta=s.Matrix([-s.I/(4*y),3/(8*y)])
Tm=-16*Ttheta
curl=lambda A:s.simplify(s.diff(A[1],x)-s.diff(A[0],y))
assert s.simplify(Tm[0]-4*s.I/y)==0
assert s.simplify(Tm[1]+6/y)==0
assert curl(Tm)==4*s.I/y**2
# Directions V_phi=-y*d_y, V_x=y*d_x.  For nabla=d-Tm:
assert s.simplify(-curl(Tm)*y*y)==-4*s.I

# A periodic smooth pure frame change, dies at the weak-coupling cusp.
f=c*s.sin(2*s.pi*x)/(2*s.pi*y)
df=s.Matrix([s.diff(f,x),s.diff(f,y)])
Tm2=Tm-16*s.I*df
assert s.simplify(curl(Tm2)-curl(Tm))==0
assert s.simplify((y*(Tm2-Tm)[0]).subs(x,0)+16*s.I*c)==0
assert s.simplify((y*(Tm2-Tm)[1]).subs(x,0))==0
# In S units a source step delta x/y=2*pi*g_c changes by -32*pi*c.
assert s.simplify((2*s.pi*y*(Tm2-Tm)[0]/s.I).subs(x,0))==-32*s.pi*c

# finite rectangle, independently integrating each edge and summing the exact
# increments of the frame phase. y0 -> x1 -> y1 -> x0 -> y0 (CCW).
def midpoint_integral(a,b,fn,n=10000):
    return (b-a)/n*sum(fn(a+(b-a)*(j+.5)/n) for j in range(n))
x0,x1,y0,y1=0.,.2,2.,2.5
t=midpoint_integral(x0,x1,lambda X:-1/(2*y0))+midpoint_integral(x1,x0,lambda X:-1/(2*y1))
exact=-(x1-x0)/2*(1/y0-1/y1)
assert abs(t-exact)<1e-12
h_theta=cmath.exp(1j*t/2)
h_measure=h_theta**(-16)
assert abs(h_measure-cmath.exp(-8j*exact))<1e-12
assert abs(h_measure-cmath.exp(.08j))<1e-12
fval=lambda xx,yy: .25*math.sin(2*math.pi*xx)/(2*math.pi*yy)
corners=[(x0,y0),(x1,y0),(x1,y1),(x0,y1),(x0,y0)]
phase_increments=[fval(*b)-fval(*a) for a,b in zip(corners,corners[1:])]
assert abs(sum(phase_increments))<1e-15
assert abs(cmath.exp(-16j*sum(phase_increments))*h_measure-h_measure)<1e-12

# Explicit 10D Clifford/Fock fixture, one chiral sector of even occupancy.
# a_i + a_i^dagger etc supply gamma(p)=sqrt(2)*a, gamma(ell)=sqrt(2)*a^dagger.
# a generic pair of complementary null momenta tests the whole 16D spinor matrix.
def annihilator(j):
    a=s.zeros(32)
    for b in range(32):
        if b&(1<<j):
            a[b^(1<<j),b]=(-1)**((b&((1<<j)-1)).bit_count())
    return a
a=annihilator(0); ad=a.T
assert a*a==s.zeros(32) and a*ad+ad*a==s.eye(32)
p=s.sqrt(2)*a; ell=s.sqrt(2)*ad
even=[b for b in range(32) if b.bit_count()%2==0]
P=(ell*p).extract(even,even)/2
assert P*P==P and P.rank()==8 and s.trace(P)==8
I=s.eye(16)
assert (I-P).rank()==8
# D404 direct matrices: a common +I shift leaves differences unchanged,
# yet shifts the odd S row by 4*pi and a1 by 1/32 in each representative.
A0=2*I; At=A0+2*P
for A in (A0,At):
    assert s.trace(A+I)-s.trace(A)==16
assert At-A0==(At+I)-(A0+I)
assert At*(I-P)==2*(I-P) and At*P==4*P
assert (At+I)*(I-P)==3*(I-P) and (At+I)*P==5*P
assert s.Rational(1,4)*s.trace(I)/128==s.Rational(1,32)

# Compensated finite chart: all occupied Grassmann source determinants invariant
# even though the split of the raw Berezin factor and insertion matrix changes.
r=s.Rational(7,5)
M=r*I
R=At
assert s.simplify((R*M.inv()).det()*M.det()-R.det())==0
print("PASS: 16D projected spinor, frame curvature, finite holonomy, and common-shift counterexample.")
print("Rectangle measure holonomy",h_measure,"; common +I shifts a1 by 1/32 if uncompensated.")
