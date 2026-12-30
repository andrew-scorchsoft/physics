"""Verify local k=2 coefficient of the pinned implemented action. Run python -B exact.py."""
from pathlib import Path
import hashlib
from sympy import pi, Rational, diff, integrate
import sympy
from sympy import Matrix, I, sqrt, eye, zeros, diag, symbols, simplify, factor, kronecker_product as kron, expand, cancel
s1=Matrix([[0,1],[1,0]])
s2=Matrix([[0,-I],[I,0]])
s3=diag(1,-1)
e=I*s2
T=[x/sqrt(2) for x in (s1,s2,s3,eye(2))]
S=[kron(e,eye(2)),kron(s3,e),kron(s1,e),I*kron(e,s1),I*kron(eye(2),e),I*kron(e,s3)]
def adj(x):return Matrix(4,4,lambda i,j:(T[i]*(x*T[j]-T[j]*x)).trace())
v,t,q=symbols('v t q',positive=True)
X=Matrix([[0,v],[t,0]])
w=Matrix([q,0])
B=diag(-adj(X)[:3,:],-adj(X.T)[:3,:])

B=B.col_join(Matrix.hstack(*[-g*w for g in T]).row_join(zeros(2,4)))
B=B.col_join(zeros(2,4).row_join(Matrix.hstack(*[g.T*w for g in T])))
def inner(x,y):return expand((x.conjugate().T*y).trace()).as_real_imag()[0]
L=Matrix(4,4,lambda i,j:inner(T[i]*X-X*T[i],T[j]*X-X*T[j])+inner(T[i]*w,T[j]*w)).subs(q**2,2*(t*t-v*v)).applyfunc(factor)
D=t*t+v*v
z=t*t-v*v
d=factor(L.det())
N=Matrix.hstack(*B.T.nullspace())
m=factor(B.extract([0,2,3,5,6,7,8,9],range(8)).det())
K=[(N[:6,:].T*kron(-2*e,adj(g)[:3,:3])*N[:6,:]).applyfunc(factor) for g in T]

R=Path(Path(__file__).resolve().parents[4])
source=(R/'papers/gravity/gravity-49/reviews/audit-v4/newmc.py').read_bytes()
assert hashlib.sha256(source).hexdigest()=='d2703ca78c5d32669fe6c4fc4f214390005bdaa446c8485de59a67f60062b11b'
print('SymPy',sympy.__version__)
def iszero(A):
    return all(cancel(x)==0 for x in A)
assert iszero(B.T*N)
assert factor(m-q**4*t**2*(t-v)**2)==0
assert factor(d-8*t**2*z**2*D)==0
assert factor(L.inv()[2,2]-1/(2*D))==0
c=K[2][0,1]
assert all(iszero(k-(c*s1 if a==2 else zeros(2))) for a,k in enumerate(K))
assert factor(c+4*sqrt(2)*(t+v)/(t-v))==0
print('minor, restriction',m,c)
print('L',L,'det L',d,'L inverse[2,2]',factor(L.inv()[2,2]))
# Row orientation under all coordinate changes in the polynomial reduction.
def sign(p):
    assert sorted(p)==list(range(len(p)))
    return (-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])
byA=[[3*a+j for j in range(3)]+[12+3*a+j for j in range(3)]+
     [56+2*a,57+2*a,64+2*a,65+2*a] for a in range(4)]
lams=[[24+16*j+4*a+k for j in range(2) for k in range(4)] for a in range(4)]
p=[row[k] for row in byA for k in [0,2,3,5,6,7,8,9]]+sum(lams,[])+[row[k] for row in byA for k in [1,4]]
assert sign(p)==1
assert sign([0,2,4,6,1,3,5,7])==1
assert (-1)**(32*31//2+4*3//2)==1
u=symbols('u:6',real=True)
W=sum((a*b for a,b in zip(u,S)),zeros(4))
assert iszero(W+W.T)
pf4=expand(W[0,1]*W[2,3]-W[0,2]*W[1,3]+W[0,3]*W[1,2])
assert expand(pf4**2-sum(a*a for a in u)**2)==0
print('permutations and sign pass, Pf of transverse block',pf4)
ratio=factor((m*c/d)**4 * (6*3+6*5)*(L.inv()[2,2]/2)**2).subs(q**16,(2*z)**8).factor()
assert factor(ratio-192*z**4/D**6)==0
print('Wick Pf / det(L)^4',ratio)
# Direct 12 by 20 Jacobian of (M1,M2,M3), in complex X,Y,I,J, Euclidean real coordinates.
def br(A,B): return A*B-B*A
def tangent(dx,dy,di,dj):
    dr=br(dx,X.T)+br(X,dx.H)+di*w.T+w*di.H
    dc=br(X,dy)+w*dj
    return Matrix([(g*h).trace().expand() for h in [dc+dc.H,I*(dc-dc.H),dr] for g in T])
directions=[]
for b in (0,1,2,3):
    for f in (1,I):
        for g in (T[:3] if b<2 else [eye(2)[:,0],eye(2)[:,1]]):
            V=[zeros(2),zeros(2),zeros(2,1),zeros(1,2)]
            V[b]=f*(g.T if b==3 else g)
            directions.append(tangent(*V))
jac=Matrix.hstack(*directions)
gram=(jac*jac.T).applyfunc(lambda x:expand(x).subs(q**2,2*z))
assert iszero(gram-4*diag(L,L,L))
print('moment Gram pass')
# Projection of iX onto the vertical tangent, holding I fixed.
eta=Matrix([inner(I*X,I*br(g,X)) for g in T])
phase=inner(X,X)-(eta.T*L.inv()*eta)[0]
assert factor(phase-D+z**2/D)==0
print('phase metric',factor(phase))
# Cartan curvature using the unit S3 convention d sigma1 = 2 sigma2 wedge sigma3.
rho,h=symbols('rho h',positive=True)
f=1-h**2/rho**4
A=sqrt(f)/rho
C=(2-f)/(rho*sqrt(f))
U=h**2/rho**6
for expr,expected in [(sqrt(f)*diff(A,rho)+A**2,2*U),(2*A/(rho*sqrt(f))-2*A*C,-2*U),
                     (sqrt(f)*diff(C,rho)+C**2,-4*U),(2*A*C-2*A**2,4*U)]:
    assert simplify(expr-expected)==0
norm=4*2*2*(4+4+16)*U**2
prefactor=(16*pi)**6*16*8*pi**3*Rational(1,2**12)*pi**12/(2**23*pi**23)
assert prefactor==1/(16*pi**2)
bulk=integrate(prefactor*norm/2*pi**2*rho**3,(rho,sqrt(h),sympy.oo))
assert bulk==Rational(3,2)
print('Riem^2',norm,'density prefactor',prefactor,'bulk',bulk)
