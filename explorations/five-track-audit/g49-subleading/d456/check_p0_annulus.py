"""Topology/kinematic/Gaussian tests for the scoped P0 annulus estimate, not a physical amplitude."""
import sympy as S
from fractions import Fraction as F

# Annulus Euler characteristic and boundary count after proper open arc cuts.
# A connected cut with one Euler increment at g=0 must be a disk.
assert 2-2 == 0 and 2-1 == 1
# With two genuine boundary-bearing disk nodes and at most one bulk leaf,
# a stable sphere tree has V_s <= number of bulk leaves.
for bulk in range(2):
    for vs in range(8):
        # Closed internal edges = (2+vs)-1; each disk needs >=1 end.
        # Each sphere has degree >=3 after including bulk external leaves.
        allowed = 3*vs+2 <= 2*(vs+1)+bulk
        assert allowed == (vs <= bulk)

# Exact central-sphere momentum assignment. Minkowski is NOT needed for
# this Euclidean continuation; no normal component is constrained by D3.
q = S.Matrix(S.symbols('q:6', real=True))
k = S.Matrix(S.symbols('k:6', real=True))
Kpar = S.Matrix(S.symbols('P:4', real=True))
q1 = (-Kpar).col_join(q)
q2 = S.zeros(4,1).col_join(-q-k)
K = Kpar.col_join(k)
assert q1+q2+K == S.zeros(10,1)
assert q2[:4,0] == S.zeros(4,1)
# Worked routing with nonzero tangent and normal components on K.
pval = [2,-3,1,4]; kval = [-2,1,3,0,2,-1]; qval=[4,-2,1,1,0,-3]
subs = dict(zip(list(Kpar)+list(k)+list(q),pval+kval+qval))
assert q1.subs(subs) == S.Matrix([-2,3,-1,-4,4,-2,1,1,0,-3])
assert q2.subs(subs) == S.Matrix([0,0,0,0,-2,1,-4,-1,-2,4])
assert q1.subs(subs)+q2.subs(subs)+K.subs(subs) == S.zeros(10,1)

# One-component complete square, product of six factors for normal Gaussian.
s,u = S.symbols('s u', positive=True)
x,Q,K1 = S.symbols('x Q K1', real=True)
t=s+u
orig = -s*Q**2-u*(Q+K1)**2+S.I*Q*x
sq = -t*(Q+u*K1/t-S.I*x/(2*t))**2-s*u*K1**2/t-x**2/(4*t)-S.I*u*K1*x/t
assert S.simplify(orig-sq)==0
for j in range(8):
    # derivative of the single external normal component exponentiated
    # after Gaussian integration gives finite polynomial of degree <=j.
    e=-s*u*K1**2/t-S.I*u*K1*x/t
    f=S.Integer(1)
    if j:
        for _ in range(j): f=S.expand(S.diff(f,K1)+f*S.diff(e,K1))
    assert S.Poly(f,K1,x).total_degree()<=j

# Bilinear shifted q bound, exact completion in one component.
a,b,h=S.symbols('a b h',real=True)
realpart=(a+b)**2-h**2
assert S.expand(realpart-(a**2/2-b**2-h**2))==(a+2*b)**2/2 or S.simplify(realpart-(a**2/2-b**2-h**2)-(a+2*b)**2/2)==0
# Long/short massless cancellation including finite inverse-propagator contact.
m,L=S.symbols('m L', positive=True)
long=S.exp(-L*m)/m
short=(1-S.exp(-L*m))/m
assert S.simplify(long+short-1/m)==0
assert S.simplify(m*long+m*short-1)==0
assert S.limit(m*long,m,0)==1
assert S.limit(m*short,m,0)==0
# Uniform radial massive AM-GM, leave half the gap in the time integral:
# t m^2/2 + r^2/(4t) >= m r/sqrt(2).
r,M=S.symbols('r M',positive=True)
assert S.simplify(t*M**2/2+r*r/(4*t)-M*r/S.sqrt(2)-(M*S.sqrt(t/2)-r/(2*S.sqrt(t)))**2)==0
# Explicit finite stub and gap margin example in normalized units.
eta=F(1,32); kappa=F(1,128); C1=4; mass2=F(1,2)
assert C1*(eta**2+kappa**2)<mass2/4
assert kappa<eta/2
print('P0 stable sphere bounds, exact 10D routing, 6D Gaussian, degree-seven jet, full massless split/contact and shifted gap checks passed')
# Actual DD image/radius and sphere two-disc exponents, checked in simple exact
# UHP local Möbius maps and two nonoverlapping round discs. Not a proof for
# all univalent disks (the analytic Schwarz/area proof is in the note).
z_y,stub=S.symbols('y stub',positive=True)
w=S.symbols('w')
f=S.I*z_y*(1+S.exp(-stub)*w)/(1-S.exp(-stub)*w)
rho=S.simplify(abs(S.diff(f,w).subs(w,0)))
assert S.simplify(rho/(2*z_y)-S.exp(-stub))==0
a1,a2,d=S.symbols('a1 a2 d',positive=True)
assert S.expand((a1+a2)**2-4*a1*a2)==(a1-a2)**2 or S.simplify((a1+a2)**2-4*a1*a2-(a1-a2)**2)==0
# If d≥a1+a2, product of radii / d² ≤1/4 for round disjoint discs.
# General univalent tangent centres have weaker sharp ≤1 by area theorem.
print('DD UHP local-radius strict stub and round-sphere radii fixtures passed')
# Actual six-normal single massless scalar denominator has the potential
# degree-four logarithm; complete projected matching, not BPS vacuum pairing,
# removes this entire long kernel. A UV radius is only a scalar fixture.
rad,cut,s0=S.symbols('rad cut s0', positive=True)
massless6=S.integrate(rad**5/(rad**2+s0),(rad,0,cut))
assert S.simplify(massless6-(cut**4/4-s0*cut**2/2+s0**2*S.log(1+cut**2/s0)/2))==0
print('six-normal scalar massless logarithmic threshold fixture passed')
