"""D349. Check the Ward rows directly from the two mixed spin bilinears.

No Fierz identity or exterior polynomials needed. An alternating tensor
is evaluated only on the four ordered labels needed for each measurement.
"""
from itertools import combinations
import sympy as s

def spin(a, i, j):
    # SWY A.6-7, with first three vector axes reversed as in DESCENT.
    p, k = divmod(a, 3)
    if max(i, j) == 3:
        return (1-2*p)*s.I**p*((1 if i == 3 and j == k else 0)
                                  -(1 if j == 3 and i == k else 0))
    return s.I**p*s.LeviCivita(k, i, j)

def pair(a, i, j):
    if i < 4 <= j:
        return s.I*spin(a,i,j-4)/2
    if j < 4 <= i:
        return -pair(a,j,i)
    return 0

def xx(i, j):
    return spin(0,i,j) if max(i,j)<4 else 0

def yy(i, j):
    return spin(0,i-4,j-4) if min(i,j)>=4 else 0

def split(indices, k):
    for ii in combinations(range(len(indices)), k):
        yield ((-1)**(sum(ii)-k*(k-1)//2),
               [indices[i] for i in ii],
               [v for i,v in enumerate(indices) if i not in ii])

def row(triple):
    # Direct derivative of Z^2+(x B x/2)(y B y/2) at chi=e0.
    dR = sum(e*(pair(0,*p)*pair(0,*q)+xx(*p)*yy(*q))
             for e,p,q in split((0,)+triple,2))
    # Independently differentiate Z/h^2 along each transverse direction.
    dZ = sum(e*pair(a,0,*p)*(pair(a,*q)-4*(a==0)*pair(0,*q))
             for e,p,q in split(triple,1) for a in range(6))
    return [-dZ,-2*dR]

W=s.Matrix([row(t) for t in [(3,4,7),(3,5,6),(1,6,7)]])
assert W==s.Matrix([[1,-3],[-1,2],[0,-1]])
print("Signed rows", W)
# Columns order z,l. Rows order density, J^2, J lambda^2, lambda^4.
F=s.Matrix([[8,-8],[2,0],[5,-2],[3,-2]])
G=W[:2,:]*F[2:,:]
assert G.det()==4
H=s.eye(4)
H[2:,2:]=W[:2,:]
P=s.Matrix([[1,0,2,0],[0,1,1,2]])*H
assert P*F==s.zeros(2) and P.rank()+F.rank()==4
assert s.Matrix([[3,-2]])*P==s.Matrix([[3,-2,8,-20]])
print("Invariant rows",P)
# V1 C0 = J h^-3 [c1 Z A + c2 h B] obtained by direct differentiation.
z,l=s.symbols('z l')
p2,p3=F[2:,:]*s.Matrix([z,l])
c1=-6*(l-z)+10*z-6*l-4*l
c2=(l-z)+l
assert s.expand(c1+4*p2-12*p3)==0 and s.expand(c2-p2+2*p3)==0
assert s.expand((l-z)-7*z+7*l+8*(z-l))==0
print("Pullback and divergence cancel the frame change.")
