"""Independent exact labelled scalar momentum census and moment check."""
import sympy as s
from itertools import combinations
Q=s.Rational
def inv(es,normals):
    v=list(map(s.Matrix,normals))
    assert sum(es)==0
    assert all(x.dot(x)==e*e for x,e in zip(v,es))
    K=sum(v,s.zeros(len(v[0]),1))
    QT=v[0].dot(v[0]); SB=sum(x.dot(x) for x in v[1:])
    K2=K.dot(K); KT=K.dot(v[0])
    dd=lambda i,j:v[i].dot(v[j])-es[i]*es[j]
    bb=sum(dd(i,j) for i,j in combinations(range(1,len(es)),2))
    tb=sum(dd(0,j) for j in range(1,len(es)))
    assert bb==K2/2-KT and tb==KT
    assert sum(v[i].dot(v[j]) for i,j in combinations(range(1,len(es)),2))==(K2-2*KT+QT-SB)/2
    return [QT,SB,K2,KT]
# A timelike tangent energy with equal-length Euclidean normal vector makes every bulk leg null.
# The normal vectors need not sum to zero.
fixtures=[
([2,-1,-1],[(2,0),(0,1),(0,-1)]),
([2,-1,-1],[(2,0),(0,1),(0,1)]),
([2,-1,-1],[(2,0),(1,0),(0,1)]),
([1,1,-2],[(1,0),(0,1),(0,-2)])]
M=s.Matrix([inv(*f) for f in fixtures])
assert M.det()!=0 and M.rank()==4
# N4 inherits all rank in the soft limit as polynomials; choose fully nonzero momenta too.
fixtures4=[
([3,-1,-1,-1],[(3,0),(0,1),(0,1),(0,-1)]),
([3,-1,-1,-1],[(3,0),(0,1),(0,1),(0,1)]),
([3,-1,-1,-1],[(3,0),(1,0),(0,1),(0,1)]),
([1,1,1,-3],[(1,0),(0,1),(0,1),(0,-3)])]
M4=s.Matrix([inv(*f) for f in fixtures4])
assert M4.rank()==4
# Source product with independently labelled top, bottoms, arbitrary common correction.
eps=s.Symbol('eps'); u,v,uT,vT,a,delta,JBB,JTB,D=s.symbols('u v uT vT a delta JBB JTB D')
def s_B_coefficient(N):
    qs=s.symbols('q:'+str(N))
    F=1
    for i in range(N):
        ui,vi=(uT,vT) if i==0 else (u,v)
        F*=1+eps*(ui+vi*qs[i])+eps**2*a*qs[i]
    F=(1+eps*delta)*F
    # derivative extracts independent labelled Q_1 and turns other Q's off.
    row=s.diff(F,qs[1]).subs({x:0 for x in qs})
    return s.expand(row.series(eps,0,3).removeO()).coeff(eps,2)
assert s.simplify(s_B_coefficient(4)-s_B_coefficient(3)-u*v)==0
# Counterexample to omitting brane-specific pair contacts: sum pair (Q_i+Q_j) = (N_B-1) S_B.
for N in [3,4]:
    qs=s.symbols('q:'+str(N))
    pair=sum(qs[i]+qs[j] for i,j in combinations(range(1,N),2))
    assert s.expand(pair-(N-2)*sum(qs[1:]))==0
# radial gamma moment in normalized r²e^-r² (r>0)
r=s.Symbol('r',positive=True); A,B=s.symbols('A B')
E=lambda f:s.simplify(s.integrate(r**2*s.exp(-r*r)*f,(r,0,s.oo))/(s.sqrt(s.pi)/4))
assert s.simplify(E(A*r+B/r)-2*(A+B)/s.sqrt(s.pi))==0
assert s.simplify(E((A*r+B/r)*r*s.sqrt(s.pi)/2)-s.sqrt(s.pi)/2*(Q(3,2)*A+B))==0
assert s.Matrix([[2/s.sqrt(s.pi),2/s.sqrt(s.pi)],[3*s.sqrt(s.pi)/4,s.sqrt(s.pi)/2]]).det()==-Q(1,2)
print('Independent Q_T/S_B/K²/K·T determinants',M.det(),M4.det(),'and source/gamma checks PASS')
