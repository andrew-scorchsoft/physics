"""Independent SWY marked-insertion moment, generating-source and IBP check.
Uses the full (R,H) joint density and integer-source coefficients, not the
candidate's invariant elimination.
"""
from sympy import (
    Matrix, Rational as Q, symbols, gamma, simplify, eye, zeros,
    factorial, expand, diff, sqrt, pi, diag
)

# SWY odd block: two λ components per flavour. Raising wbar swaps its
# two components, so the orientation determinant is w dot wbar.
w0,w1,v0,v1,yp,ym = symbols('w0 w1 v0 v1 yp ym')
B2=Matrix([[yp*w0,yp*w1],[-ym*v1,ym*v0]])
assert expand(B2.det()) == expand(yp*ym*(w0*v0+w1*v1))
# Check skew-block Pfaffian independence of μμ terms via determinant,
# with integer generic matrices of both orientations and nonzero μμ terms.
B=diag(*[B2.subs({w0:2,w1:3,v0:5,v1:7,yp:i+2,ym:i+5}) for i in range(4)])
D=Matrix(8,8,lambda i,j: (i-j)*(i+j+1))
Z=zeros(8).row_join(B).col_join((-B.T).row_join(D))
assert Z.det() == B.det()**2

# Unnormalised measure R^(n+5) H^2 exp(-R^2-RH). The numerator
# for each monomial R^r H^h is computed directly from the two integrals.
def I(n,r=0,h=0):
    return gamma(3+h)*gamma(Q(n+3+r-h,2))/2

# Coefficients of R,H multiplying fractional marks on measure, quartic,
# chi²R, two Yukawas, chi μμ and the single common source.
# Compute inner products directly with monomials, not candidate code.
def row(n):
    A=[]
    for r,h in [(1,0),(0,1)]:
        for coeff,dr,dh in [(1,0,0),(-1,2,0),(-1,1,1),(4,0,0),(4,0,0),(0,0,0),(n,0,0)]:
            A.append(simplify(coeff*I(n,r+dr,h+dh)/I(n,1,0)))
    return Matrix([A])

rows=Matrix.vstack(*[row(n) for n in (0,2,4,6,8,10)])
assert rows.rank()==3
print("Independent projected rows n=0,2,4:", rows[:3,:])
# Difference of rows isolates the quartic versus photon source mark.
target=zeros(1,14)
target[0,1]=-Q(2,3)
target[0,6]=Q(4,3)
assert row(4)-Q(4,3)*row(2)+Q(1,3)*row(0)==target

# Derive pullback variation directly: infinitesimal homogeneous radial
# vector fields, including Jacobians for conditional H coordinate.
R,H=symbols('R H',positive=True)
S=R*R+R*H
n=symbols('n',integer=True,nonnegative=True)
# Reduced measure R^(n+5)H²; this includes Berezin saturation and n sources.
for a,b in [(1,0),(R,0),(H,0),(0,1),(0,R),(0,H)]:
    dR=2*a*R; dH=2*b*H
    B=expand(diff(dR,R)+diff(dH,H)+(n+5)*dR/R+2*dH/H-dR*diff(S,R)-dH*diff(S,H))
    for j in [0,2,4]:
        x=expand(B.subs(n,j))
        assert simplify(sum(c*I(j,p.as_powers_dict().get(R,0),p.as_powers_dict().get(H,0))
                            for c,p in [u.as_coeff_Mul() for u in x.as_ordered_terms()]))==0

# Auxiliary Gaussian sign: evaluate exact completion of square and determinant.
K,L,xi=symbols('K L xi',positive=True)
m,dK,dL=symbols('m dK dL')
from sympy import log
logZ=(log(2*pi)-log(K))/2-L**2*R**2/(2*K)
z=simplify(m+dK*K*diff(logZ,K)+dL*L*diff(logZ,L))
assert simplify(z-(m-dK/2-(2*dL-dK)*L**2*R**2/(2*K)))==0

# Existing angular source generating function sinh(jR)/(jR), with even n.
# An INDEPENDENT two-source contact R j² is not a per-leg mark.
def pair_row(n):
    return 0 if n<2 else simplify(I(n,-1,0)/I(n,1,0)*factorial(n+1)/factorial(n-1))
for n in (0,2,4,6,8):
    assert pair_row(n)==Q(2*n*(n+1),n+2)
m=zeros(14,1);m[0]=-6;m[7]=2 # contact compensation -6R+2H only
F=[simplify((row(n)*m)[0]+pair_row(n)) for n in (0,2,4)]
assert F==[0,0,Q(8,3)]
# q_R=p_R=0: two lower projected zeroes plus U_R=0 fails when one
# allows merged source contacts. This is a formal, not physical, mark.
print("Merged contact countermodel F(0),F(2),F(4):", F)
print("Odd determinant, direct two-variable moments, finite-divergence identities, Gaussian and merged-contact checks passed.")
