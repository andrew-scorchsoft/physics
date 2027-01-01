"""Independent D394 counting and angular/soft audit; no import from candidate."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import factorial
import sympy as s

# Generate odd sum and auxiliary powers first, then distribute even budget.
def choices(D,j):
    budget=8*D-4*j+4
    out=[]
    for nm in range(0,max(0,budget//3)+1,2):
        for l in range(nm+1):
            m=nm-l
            for x in range(max(0,(budget-3*nm)//4)+1):
                z=budget-3*nm-4*x
                if z<0 or z%2: continue
                for c in range(z//2+1):
                    w=z//2-c
                    if (m+w)%2 or (m-l+2*c)%4:continue
                    if D and j and w+m==0:continue
                    out.append((w,c,m,l,x))
    return out
for D,j,expected in [(1,0,(22,18)),(1,1,(5,4)),(1,2,(1,1)),(1,3,(0,0)),(0,0,(3,3)),(0,1,(1,1)),(0,2,(0,0))]:
    cs=choices(D,j)
    # λ count fixes number of Yukawa terms and leftover μ mass pairs.
    kept=[row for row in cs if 0<=8-row[3]<=8-row[2] and (row[3]-row[2])%2==0]
    assert (len(cs),len(kept))==expected
    for w,c,m,l,x in kept:
        # independently count w and χ powers from all four external photons,
        # additional insertion and required exponential terms.
        ny=8-l; nm=(8-m-ny)//2
        nu=F(w+ny+2*(4-j),2)+1
        beta=F(c+nm,2)+2
        # Dropping exp(-q²R²) on h>=H gives exponent h^(β−ν−1).
        assert beta-nu-1<=-5
        assert beta+1>=3
print("Independent count, Yukawa/mass selection and radial envelope pass")

# Uniform Hopf distribution using stereographic parametrization of its image:
# w=sqrt(R)(cos(θ/2),exp(iφ)sin(θ/2)); n=(sinθ cosφ,sinθ sinφ,cosθ).
# -n is θ→π−θ and φ→φ+π, preserving positive sphere area.
# Concrete rational fixture: choose two null spinor matrices, solve the
# remaining two using independent undotted spinors to implement momentum conservation.
a=[s.Matrix([2,1]),s.Matrix([1,-1]),s.Matrix([1,0]),s.Matrix([0,1])]
b=[s.Matrix([1,3]),s.Matrix([2,-1]),None,None]
M=-(a[0]*b[0].T+a[1]*b[1].T)
b[2],b[3]=M[0,:].T,M[1,:].T
assert sum((u*v.T for u,v in zip(a,b)),s.zeros(2))==s.zeros(2)
br=lambda u,v:s.det(s.Matrix.hstack(u,v))
amp=br(a[0],a[1])**4*br(b[0],b[1])**2*br(b[2],b[3])**2
assert amp!=0
print("Independent nonvanishing raw p8 contact kinematic polynomial:",amp)
# This is kinematic only; no supersymmetric completion asserted.

# Degree-6 singleton: b=r or 8−r is bulk degree, o=6−b brane degree.
# Complementary physical hard input has component degree 4−o.
for r in range(9):
    os=[6-b for b in (r,8-r) if 0<=6-b<=4]
    if not os:
        assert r in [0,1,7,8]
    else:
        val=[F(r,2)+1-2+F(abs(2-o),2) for o in os]
        assert min(val)=={2:1,3:1,4:1,5:2,6:3}[r]
# In δ8(Q), count paired-soft and single-soft slots from conservation of b:
# a single-soft wedge coefficient costs 1/2, other pairs cost 1.
for r in range(9):
    for b in {r,8-r}:
        exps=[]
        for n2 in range(5): # fully soft flavor slots
            n1=b-2*n2
            n0=4-n1-n2
            if min(n0,n1,n2)<0:continue
            exps.append(F(r,2)+n0+F(n1,2)+n2-2-1)
        assert min(exps)>=1
print("Independent homogeneous soft exponent checks pass")
