"""Six-dimensional component tests, no physical matching assumed."""
import sympy as S
from itertools import combinations
a,b,c,d=S.eye(4).columnspace()
def wedge(x,y):
    return x*y.T-y*x.T
u=S.symbols('u')
v=-1-u
U=[(a,b),(c,d),(a+c,u*b+v*d),(v*a-u*c,b-d)]
p=[wedge(*x) for x in U]
assert sum(p,S.zeros(4)).applyfunc(S.expand)==S.zeros(4)
def minor(*x):
    return S.det(S.Matrix.hstack(*x))
assert minor(a,b,c,d)==1
assert S.diff(minor(a,b,*U[2]),u)!=0
assert minor(*U[1],U[2][0],U[3][0])==0
assert minor(*U[1],U[2][0],U[3][1])!=0
assert minor(a,d,U[2][0],U[3][1])!=0
def pair(l1,l2,z3,z4):
    return S.Matrix([[l1.dot(z3)*l2.dot(z4),l1.dot(z4)*l2.dot(z3)]])
assert S.Matrix.vstack(*(pair(x,y,U[2][0],U[3][1]) for x,y in [(c,b),(d,a)])).rank()==2
P=pair(c,a,U[2][0],U[3][0])
assert S.Matrix.vstack(P.subs(u,1),P.subs(u,2)).rank()==2
assert S.Matrix([list(S.eye(4)[:,i]+S.eye(4)[:,j]) for i,j in combinations(range(4),2)]).rank()==4
x,y=S.symbols('x y',positive=True)
G=4*S.log(S.sqrt(x)+S.sqrt(y))
assert S.diff(G,x).subs({x:1,y:1})==1
assert S.simplify(G.subs({x:1,y:1})-2*S.log(4))==0
print('Common shell, minors, rank tests and twist regular part pass')
