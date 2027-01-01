"""Test the double conversion, the lower tree and both spectator weights."""
from sympy import Matrix, Poly, expand, symbols, simplify, gamma, Rational as Q
from check_three_bulk import interpolate
row,(u,v,w,j,l)=interpolate()
def double(R):
    return simplify(((R[1]-u*R[2]/l)/2).subs(j,0))
assert double(row)==4*l**2
a,c,e,m=symbols("a c e m")
L=Matrix([[l-j,w,-v]])*Matrix([[e,m,m],[m,e,m],[m,m,e]])
L+=Matrix([[(2*c-a)*(l-j),l*a,-j*a]])
eq=Poly(L[0],j,l,v,w).coeffs()+[L[1].diff(w)]
assert Matrix(eq).jacobian([a,e,m]).rank()==3
low=L.subs({e:0,m:0,a:2*c})
assert expand(low[0])==0 and double(low)==c*l
def moment(n):
    return 2**n*gamma(Q(3+n,2))/gamma(Q(3,2)) if n>=0 else gamma(1)/(2*gamma(Q(3,2)))
Y=moment(3)/(moment(2)*moment(1))
X=moment(1)/(moment(2)*moment(-1))
assert Y==Q(4,3) and X==Q(2,3) and Y-X/2==1
print("Double residues, spectator weights and single-leg transfer passed.")
