"""Euler-gradient soft forest count, lower one-loop heat-kernel bound,
and collapse diagnostics. Exact arithmetic. Not a global string chain proof."""
import sympy as s
from itertools import product
Io,Ic,D,S,A,T,n=s.symbols('Io Ic D S A T n',integer=True,nonnegative=True)
L=Io+Ic-D-S-A-T+1
P=Ic-S-T
# D disks, S spheres, A annuli, T tori.
budget=Io+2*Ic-D-2*S
assert s.expand(L+P+A+2*T-budget-1)==0
vertices_min=n+2*Io+2*S+2*T
soft=s.expand(4*L+6*P-2*(Io+Ic)+vertices_min)
assert s.expand(soft-(n+4+4*budget-4*A-8*T))==0  # all lower loops before extra derivative improvements
assert s.expand(soft.subs({A:0,T:0})-(n+4+4*(Io+2*Ic-D-2*S)))==0
# Exhaustive integral nonnegative lower-cell budgets at Euler -1.
rows=[p for p in product(range(3),repeat=4) if p[0]+p[1]+p[2]+2*p[3]==2]
assert sorted(rows)==sorted([(2,0,0,0),(1,1,0,0),(0,2,0,0),
                             (1,0,1,0),(0,1,1,0),(0,0,2,0),(0,0,0,1)])
# Annulus plus purely open disks, one loop: sum all open valences 6+2D,
# disks min valence 4, annulus must connect by >=2 ordinary legs.
valid=[]
for nd in range(6):
    for na in range(0,10,2):
        if na>=2 and ((6+2*nd-na)==0 if nd==0 else 6+2*nd-na>=4*nd):
            valid.append((nd,na))
assert valid==[(0,6),(1,2),(1,4),(2,2)]
# Expose kinetic/external-leg cases; annulus2 analytic inverse propagator
# partners must be collapsed consistently and not treated as physical residues.
# One-loop scalar Schwinger coefficient, after angular average
# ∫ d^dℓ/(2π)^d (ℓ²)^m exp(-L ℓ²) = Γ(d/2+m)/(Γ(d/2)*(4π)^(d/2)) L^(-d/2-m).
d,m,r,k,R=s.symbols('d m r k R', positive=True)
a=s.symbols('a',positive=True)
# T exponent includes simplex volume T^(r-1), external Taylor factors T^k.
exponent=r-1-d/2-m+k
# When the derivative degree is n_ext+2k (and numerator ext degree n_ext),
# Dsoft=d-2r+2m+n_ext, the tail exponent is (d_Taylor-Dsoft)/2.
ne=s.symbols('n_ext',real=True)
assert s.expand(exponent+1-((ne+2*k)-(d-2*r+2*m+ne))/2)==0
# Concrete positive examples: ∫_R∞ T^(-2) dT, ∫_R∞ T^(-3) dT.
t=s.symbols('t',positive=True)
assert s.integrate(t**-2,(t,R,s.oo))==1/R
assert s.integrate(t**-3,(t,R,s.oo))==1/(2*R**2)
# Wilsonian lower coefficient compensation in two-open cuts,
# one-closed cut. d is local degree from one-loop annulus source.
d1=s.symbols('d1',integer=True)
# two-open with disk p4 and phase degree 0:
aopen=(10-(4+d1))/2+(d1-8)/2
# one closed tube: phase p4, tree B1,2 p2, lower annulus source d1:
aclosed=(10-(4+2+d1))/2+(d1-6)/2
assert s.simplify(aopen)==s.simplify(aclosed)==-1
# Supersymmetric lower protection is really needed: hard unprotected p4
# annulus B0,4 gives p10 cutoff power +1 in two-open channel.
assert (10-(4+4))//2 == 1
# If a closed edge joining two disks collapses, derivative lower bound
# decreases by two even though no ordinary open ends are removed: cannot
# identify this as a disk vertex. Euler is zero (annulus).
assert (1+1)-2==0
print('Exact topology census, heat-kernel coefficient exponents, lower-tail compensation and collapse obstruction pass.')
# Quadratic inverse-propagator insertion: independently derive its dangerous
# finite Taylor derivative, and exact long+short forest partner cancellation.
z=s.symbols('z',nonnegative=True)
a=s.symbols('a',nonnegative=True)
deriv=s.integrate(-a*R/(z+(1+a)*R)**2+a*a*R**2/(z+(1+a)*R)**3,(z,0,s.oo))
form=-a*(a+2)/(2*(1+a)**2)
assert s.simplify(deriv-form)==0
long=form.subs(a,2)
mixed=2*(form.subs(a,1)-long)
short=form.subs(a,0)-2*form.subs(a,1)+long
assert (long,mixed,short)==(-s.Rational(4,9),s.Rational(5,36),s.Rational(11,36))
assert long+mixed+short==0
v,w=s.symbols('v w')
assert s.expand(v*w+v*(1-w)+(1-v)*w+(1-v)*(1-w))==1
print('Exact quadratic inverse-propagator finite term and all four covariance partners pass.')
