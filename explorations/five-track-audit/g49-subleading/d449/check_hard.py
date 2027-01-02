#!/usr/bin/env python3
"""Exact/scoped D449 tests; no physical string amplitude."""
import itertools
import math
from fractions import Fraction as F
import numpy as np

# Two-pair disk example: h-normalised free boundary factor, exact.
x = [0, 1, 2, 3]
sig = [1, -1, 1, -1]
factor = F(1, 2)**4
for i, j in itertools.combinations(range(4), 2):
    factor *= F(abs(x[i]-x[j]))**(2*sig[i]*sig[j])
assert factor == F(1, 9)
# For ordinary circular disjoint disks, exact tests of conformal-radius bound.
rng = np.random.default_rng(63149)
for p in range(1, 6):
    for _ in range(80):
        pts = [0]
        for k in range(2*p-1):
            pts.append(pts[-1] + int(rng.integers(1, 11)))
        radii = [F(min(abs(a-b) for j, b in enumerate(pts) if i != j), 2)
                 for i, a in enumerate(pts)]
        value = math.prod(radii)
        for i, j in itertools.combinations(range(2*p), 2):
            value *= F(abs(pts[i]-pts[j]))**(2*(-1)**(i+j))
        assert value <= 1

# Squeezed coherent envelope, real finite-mode complete square tests.
for n in (1,2,5,10,24):
    for _ in range(30):
        mat = rng.normal(size=(n,n))
        A = mat.T@mat
        # Nonnegative complement via J=A origin, c=1/2 origin.A.origin.
        origin = rng.normal(size=n)
        j = A@origin
        c = 0.5*origin@j
        M = np.linalg.inv(np.eye(n)+A)
        mu = M@j
        Sren = c-0.5*j@mu
        B = 2*M-np.eye(n)
        ell = math.sqrt(2)*mu
        assert np.linalg.norm(B, 2) <= 1+1e-10
        assert (ell@ell) <= 4*Sren+1e-9
        s = np.diag(np.exp(-np.arange(1,n+1,dtype=float)))
        BL = s@B@s
        ll = s@ell
        u = math.exp(-2)
        exact = -0.5*np.linalg.slogdet(np.eye(n)-BL@BL)[1]+ll@np.linalg.solve(np.eye(n)-BL,ll)-2*Sren
        upper = -0.5*np.linalg.slogdet(np.eye(n)-BL@BL)[1]+(4*u/(1-u)-2)*Sren
        assert exact <= upper+1e-8
        assert 4*u/(1-u) < 1

# One-neck theta half-period relation by independent direct theta series.
def theta(a,b,z,t):
    return sum(np.exp(-np.pi*t*(n+a)**2+2j*np.pi*(n+a)*(z+b)) for n in range(-25,26))
for t in (1.,2.,5.,10.,16.):
    q = np.exp(-np.pi*t)
    for x in np.linspace(-0.5,0.5,21):
        for y in (-0.15,0.,0.15):
            z=x+1j*y
            # theta[a,b](z+tau/2) = factor theta[a+1/2,b](z).
            for b in (0.,0.5):
                left=theta(0.5,b,z+0.5j*t,t)
                right=q**(-0.25)*np.exp(-1j*np.pi*(z+b))*theta(1.,b,z,t)
                assert abs(left-right) < 1e-9*max(1,abs(right))
                if t>=5:
                    assert abs(theta(0.,b,z,t)-1)<1e-5

# Canonical annulus picture and component counting.
rows=set()
for P in range(3):
    for b in range(2*P+1):
        m=2*P-b
        for a,l,h,no,nns,nrr in itertools.product(range(5),range(9),range(9),range(3),range(2),range(2)):
            if nns+nrr>1 or (h+l+m)%2:
                continue
            # D447 topology exponent including retained scalings.
            cost=2*no+4*(nns+nrr)+4*P+a-b+F(3*l-m,2)
            if cost>4: continue
            N=no+2*nns+nrr+a+b+F(h+l+m,2)
            assert N.denominator==1
            assert N<=8
            if N==0:
                assert no==nns==nrr==a==b==h==l==m==0
            if P==1:
                assert nns+nrr==0
                if b==0: assert no==l==0 and a<=1
                elif b==1: assert no==0
                else: assert no<=1
            if P==2: assert b==4 and a==l==no==nns==nrr==0
            rows.add((P,b,m))
assert rows=={(0,0,0),(1,0,2),(1,1,1),(1,2,0),(2,4,0)}

# Reduced source shell and artificial source exponent.
def density(a,b,p,d):
    if not 0<=b<=a<=8 or (a-b)%2:
        return None
    return F(-7)+F(3*a-b,2)-p+d
assert density(1,1,1,0)==-7
assert density(1,1,1,1)==-6
assert density(8,0,0,1)==6
assert density(1,3,1,0) is None
assert -7-2+F(3,2)==F(-15,2)
assert -7-2+F(3,2)+1==F(-13,2)

# Ordinary weighted heat-kernel bound leaves strictly positive mass gap
# after completing square; an explicit choice for rational examples.
for m in (F(1),F(2),F(3)):
    a=m/2
    eta=F(1,2)
    assert m*m-a*a/eta>0
# Bare physical scaling: measure epsilon^14 becomes epsilon^8.
scaled=6-4-8*F(3,2)+8*F(1,2)
assert 14+scaled==8
assert 14+6==20
print("D449 disk, Gaussian, theta, picture and source-shell checks passed.")
