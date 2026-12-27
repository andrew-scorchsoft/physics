"""1) xi-invariant of S^3/Q8 for rho minus 2 copies of trivial (Donnelly/APS defect formula).
2) Explicit K3 = 3 diagonal quadrics in P^5 with a free Z2xZ2 (Hitchin/Enriques type) - exact checks."""
from fractions import Fraction as F
from itertools import combinations
# Q8 in SU(2) on C^2. Spinors at the fixed point: S+ - S- trace = +-(2-tr g); det(1-g on R^4)=(2-tr g)^2
cl=[(1,-2,-2),(6,0,0)]     # (size, tr g, chi_rho(g)), omitting identity
print("xi(rho)-2xi(1) on S^3/Q8, up to orientation sign =",sum(F(n*(c-2),1)*F(1,2-tr) for n,tr,c in cl)/8)
print("eight copies:",8*sum(F(n*(c-2),1)*F(1,2-tr) for n,tr,c in cl)/8,"(odd, so ind_rho(W) is odd)")
# other spin structures: twist by a sign character eps of Q8 (rho x eps = rho, 1->eps)
for name,s in (("eps with kernel <i>",[(1,-2,1),(2,0,1),(4,0,-1)]),):
    print(name, sum(F(n*e*((-2 if tr==-2 else 0)-2),2-tr) for n,tr,e in s)/8)
A=[(1,1,1),(1,2,3),(1,5,-1)]; B=[(1,1,1),(-1,-4,-6),(2,-3,7)]
M=[a+b for a,b in zip(A,B)]
def det3(m): return (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))
minors={c:det3([[r[k] for k in c] for r in M]) for c in combinations(range(6),3)}
print("all 20 minors non-zero (smooth complete intersection => K3):",all(minors.values()))
print("sigma:(x,y)->(x,-y) free: det A, det B non-zero:",det3(A),det3(B))
print("tau:(x,y)->(conj x,conj y): Q1 = |x|^2+|y|^2>0 on real points: ",all(v>0 for v in M[0]))
print("sigma tau: x real, y imaginary: A2(x)-B2(y') definite:",all(v>0 for v in A[1]) and all(v<0 for v in B[1]))
