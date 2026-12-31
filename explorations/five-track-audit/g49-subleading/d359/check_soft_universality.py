import sympy as s
from math import prod
# 6D-null M5 four-point compact momenta, P1,P2 zero torus charges,
# P3=q, P4=-q. Orthogonality of two scalar flavours gives DBI component
# = (x14*x23+x13*x24 - x12*x34)/T.
a,b=s.symbols("a b",real=True) # x12, x13
# 6D null conservation x12=x34=a, x13=x24=b, x14=x23=-a-b
x12=x34=a; x13=x24=b; x14=x23=-a-b
A=x14*x23+x13*x24-x12*x34
assert s.expand(A+2*x13*x23)==0
e,B,A0=s.symbols("eps B A0",real=True)
soft=s.expand(A.subs({a:e**2*A0,b:e*B}))
assert soft.coeff(e,2)==2*B**2
M,c,lam=s.symbols("M c lam",nonzero=True)
# The proposed compact-only scalar coefficient is 4 c λ² M⁴.
assert s.expand(4*c*lam**2*M**4*soft).coeff(e,2)==8*c*lam**2*M**4*B**2
# Exact constant-slope identity: determinant lemma and inverse to order b²
# 2D sample Euclidean base sufficient for tensor dimensions; general proof in report.
u,v,p1,p2,z,m,T=s.symbols("u v p1 p2 z m T")
vec=s.Matrix([u,v]);p=s.Matrix([p1,p2])
g=s.eye(2)+z*vec*vec.T/T
assert s.simplify(g.det()-(1+z*(u*u+v*v)/T))==0
Ginv=s.eye(2)-z*(vec*vec.T)/(T+z*(u*u+v*v))
assert s.simplify(g.inv()-Ginv)==s.zeros(2)
# Quadratic kernel f(p²)=r(p²)(p²+m²). At pole r=1 by canonical LSZ.
q=s.symbols("q");f=s.Function("f")
flin=s.diff(s.sqrt(g.det())*f((p.T*Ginv*p)[0]),z).subs(z,0)
expected=((u*u+v*v)/2*f(p1*p1+p2*p2)-(u*p1+v*p2)**2*s.Subs(s.Derivative(f(q),q),q,p1*p1+p2*p2))/T
assert s.simplify(flin-expected)==0
print("Scalar flavour amplitude & soft order",soft)
print("Countermodel changes universal coefficient by",8*c*lam**2*M**4*B**2)
print("Induced metric kernel variation exact:",expected)
# Explicit generic 4-particle 6D null momenta with 8 spinor columns;
# two zero-mode momentum blocks from off-diagonal massless spinors.
# Construct using physical real kinematics via arbitrary M, photon pair in COM.
# P1,P2 photons along z, P3/P4 massive hard pair with internal charge ±q.
# choose all incoming and p1,p2 positive energies e, p3,p4 negative energies −e.
# Four momenta 6D null and sum zero, with e²=P²+M².
# rational P=3, M=4, e=5. photons can have spatial opposite x.
J=s.Matrix([[0,1],[-1,0]])
def mom(E,X,Y,Z,U,V):
    # complex antisymmetric matrix whose Pf= -E²+X²+Y²+Z²+U²+V².
    # offdiag pσ, compact p12=U+iV, p34=U−iV
    B=s.Matrix([[E+Z,X-s.I*Y],[X+s.I*Y,E-Z]])
    C=(U+s.I*V)*J;D=(U-s.I*V)*J
    return s.BlockMatrix([[C,B],[-B.T,D]]).as_explicit()
mat=[mom(5,5,0,0,0,0),mom(5,-5,0,0,0,0), mom(-5,0,0,3,4,0),mom(-5,0,0,-3,-4,0)]
assert sum(mat,s.zeros(4))==s.zeros(4)
def spinors(P):
    for i in range(4):
        for j in range(i+1,4):
            if P[i,j]!=0:
                a=P[:,j];b=-P[:,i]/P[i,j]
                L=s.Matrix.hstack(a,b)
                assert s.simplify(P-L*J*L.T)==s.zeros(4)
                return L
    raise AssertionError()
L=s.Matrix.hstack(*[spinors(P) for P in mat])
J8=s.diag(*([J]*4))
assert L.rank()==4
assert L*J8*L.T==s.zeros(4)
# Derivative vectors D=J8 L^T annihilate linear Q=L eta.
D=J8*L.T
assert D.rank()==4 and L*D==s.zeros(4)
assert len(L.nullspace())==4
# All invariant Grassmann polynomials: choose Q rows plus basis for other 4 coordinates.
basis=list(L.rowspace())
assert len(basis)==4
for i in range(8):
    unit=s.eye(8)[i,:]
    if s.Matrix.vstack(*basis,unit).rank()>len(basis):
        basis.append(unit)
transform=s.Matrix.vstack(*basis)
assert transform.rank()==8
TD=transform*D
assert TD[:4,:]==s.zeros(4)
assert TD[4:,:].rank()==4
print("Generic 6D Q rank/derivative quotient rank per R index:",L.rank(),TD[4:,:].rank())
# A separate linearly supersymmetric, compact-only scalar multiplier
# invisible for entirely q=0; compatible with the double-soft Ward condition.
# sum_{i<j} (q_i*q_j)(P_i dot P_j)=-M² x34=-M² x12.
qvec=[0,0,M,-M]
dots={(0,1):a,(0,2):b,(0,3):-a-b,(1,2):-a-b,(1,3):b,(2,3):a}
Dpoly=sum(qvec[i]*qvec[j]*d for (i,j),d in dots.items())
assert s.expand(Dpoly+M**2*a)==0
assert s.expand((Dpoly*A).subs({a:e**2*A0,b:e*B})).coeff(e,2)==0
assert s.expand((Dpoly*A).subs({a:e**2*A0,b:e*B})).coeff(e,4)==-2*M**2*A0*B**2
print("Derivative-dressed finite-torus invariant contributes starting ε⁴, compatible with tilt.")
# Classify symmetric degree-four scalar polynomials in M² and s,t,u, s+t+u=0,
# with only a pair of equal-mass opposite charges, separate exchanges of
# massless legs or massive legs (t↔u). t−u changes sign.
mu,s0,t0,diff=s.symbols("mu s t d")
basis=[mu**2,mu*s0,mu*diff,s0**2,s0*diff,diff**2]
even=[r for r in basis if r.subs(diff,-diff)==r]
assert even==[mu**2,mu*s0,s0**2,diff**2]
print("Symmetric degree-four scalar multipliers span",even)
