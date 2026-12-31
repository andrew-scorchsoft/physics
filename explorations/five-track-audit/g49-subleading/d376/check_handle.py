"""Exact handle boundary period/Hodge and all-ordering KN reduction.
This does not compute the global open-string supermoduli measure normalization."""
import sympy as S
from itertools import product
I=S.I
x,y,l,v,q=S.symbols('x y l v q',real=True)
a,b,c=S.symbols('a b c',real=True)
s,t=S.symbols('s t')
u=-s-t
E=S.Matrix([[0,1],[-1,0]])
M=S.Matrix([[a,b],[b,c]])
def contract(pair):
    disjoint=list(pair)
    acc=0
    for i,j,k,m in product(range(2),repeat=4):
        idx=(i,j,k,m)
        f=(-s*E[i,m]*E[j,k]+t*E[i,j]*E[k,m])
        for r,p in disjoint: f*=M[idx[r],idx[p]]
        acc+=f
    return S.expand(acc)
D=M.det()
assert S.expand(contract(((0,1),(2,3)))+2*s*D)==0
assert S.expand(contract(((0,2),(1,3)))+2*u*D)==0
assert S.expand(contract(((0,3),(1,2)))+2*t*D)==0
total=sum(h*h*contract(p)/4 for h,p in ((s,((0,1),(2,3))),(u,((0,2),(1,3))),(t,((0,3),(1,2)))))
assert S.expand(total+S.Rational(3,2)*s*t*u*D)==0
# Half-period pair H, in the Antoniadis/Taylor normalization.
H=S.Matrix([[y-l/2,-l/2],[-l/2,l/2]])
U=S.Matrix([[1,1],[-I,I]])/S.sqrt(2)
Hreal=S.simplify(U*H*U.conjugate().T)
A=S.diag(y-l,y+l)
assert S.simplify(Hreal.applyfunc(S.re)-A/2)==S.zeros(2)
B=-Hreal.applyfunc(S.im)
# Independent period calculation: beta tangential pullback on C vanishes.
ba=S.Matrix([0,-1])/S.sqrt(2)
bb=S.Matrix([y-l,-x])/S.sqrt(2)
assert S.simplify(S.det(S.Matrix.hstack(ba,bb))+B[0,1])==0
Mphys=S.simplify(4*S.pi*(A/4-B*A.inv()*B.T))
assert S.simplify(Mphys-S.pi*2*l*A/(y+l))==S.zeros(2)
assert S.simplify(Mphys.det()-4*S.pi**2*l**2*(y-l)/(y+l))==0
# Symplectic conversion into the adapted KPS basis.
O=S.Matrix([[x+I*y,-I*l],[-I*l,-x+I*y]])
N=S.Matrix([[1,-1,0,0],[0,0,1,1],[0,0,1,0],[0,-1,0,0]])
J=S.BlockMatrix([[S.zeros(2),S.eye(2)],[-S.eye(2),S.zeros(2)]]).as_explicit()
assert N*J*N.T==J
d,c0,b0,a0=N[:2,:2],N[:2,2:],N[2:,:2],N[2:,2:]
coord=S.simplify(c0*O+d)
assert S.simplify(coord.det()-2*I*(y-l))==0
O2=S.simplify((a0*O+b0)*coord.inv())
Tnew=S.Matrix([[x*x+y*y-l*l,-x],[-x,1]])/(2*(y-l))
assert S.simplify(O2-S.Matrix([[0,S.Rational(1,2)],[S.Rational(1,2),0]])-I*Tnew)==S.zeros(2)
assert S.simplify(Tnew.det()-(y+l)/(4*(y-l)))==0
weight=1/((y+l)**2*(y-l)**3)
assert S.simplify(weight*(2*(y-l))**5-2/Tnew.det()**2)==0
# SL2 factors and the exact hyperbolic radial integral.
Q=S.symbols('Q',positive=True)
fq=S.exp(-q)*S.sinh(q)**2
primitive=S.exp(q)/4-S.Rational(2,3)+S.exp(-q)/2-S.exp(-3*q)/12
assert S.simplify(S.expand((S.diff(primitive,q)-fq).rewrite(S.exp)))==0
assert primitive.subs(q,0)==0
area=S.integrate(1/S.sqrt(1-x*x),(x,-S.Rational(1,2),S.Rational(1,2)))
assert area==S.pi/3
assert S.limit(primitive-S.exp(q)/4,q,S.oo)==-S.Rational(2,3)
# Independent physical plus-parameter cutoff in actual y,l coordinates.
z,r,A0=S.symbols('z r A0',positive=True)
d=(z-r)**2/(8*z**3*r**2)
vint=S.integrate(d,(r,A0/z,z))
assert S.simplify(vint-(1/A0+(2*S.log(A0)-4*S.log(z))/z**2-A0/z**4)/8)==0
p=S.integrate(vint,z)
pf=S.simplify(S.limit(p-z/(8*A0),z,S.oo)-p.subs(z,S.sqrt(A0)))
assert S.simplify(pf+2/(3*S.sqrt(A0)))==0
print('All pairing, half-period, Hodge, modular conversion, and independent cutoff checks pass.')
