"""Independent exact handle matching and shape Jacobian checks."""
import sympy as s
from itertools import product
a,b,c=s.symbols('a b c')
M=s.Matrix([[a,b],[b,c]])
E=s.Matrix([[0,1],[-1,0]])
P=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
d=M.det()
target=[[0,2,2],[2,0,-2],[-2,-2,0]]
for i, pairs in enumerate(P):
    for j, deltas in enumerate(P):
        ans=0
        for k in product(range(2),repeat=4):
            ans += s.prod(M[k[u],k[v]] for u,v in pairs)*s.prod(E[k[u],k[v]] for u,v in deltas)
        assert s.expand(ans-target[i][j]*d)==0
S,T=s.symbols('S T')
U=-S-T
coeff=s.Matrix([U-T,S-T,S-U])
assert s.Matrix(target)*coeff==s.Matrix([6*S,6*U,6*T])
assert s.expand(6*(S**3+T**3+U**3)-18*S*T*U)==0
r,v,e=s.symbols('r v eps',positive=True)
rho=r*v; sig=v/r
y=(rho+sig)/2;l=(sig-rho)/2
jac=s.factor(s.det(s.Matrix([y,l]).jacobian([v,r])))
assert s.simplify(jac+v/r)==0
kernel=l*l*rho/sig
weight=sig**-2*rho**-3
assert s.simplify(kernel*weight*v/r-(1-r*r)**2/(4*r*r*v*v))==0
val=s.integrate((1-r*r)**2/(4*r*r),(r,e,1))*s.pi/3
assert s.simplify(val-s.pi/12*(1/e-s.Rational(8,3)+2*e-e**3/3))==0
assert s.limit(val-s.pi/(12*e),e,0)==-2*s.pi/9
print("all exact matching, Jacobian and reduced finite-part checks passed")
