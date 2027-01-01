"""Independent D396 BV, saturated Pfaffian and opposed-boundary checks."""
import sympy as s
import itertools

def pf(A):
    A=s.MutableDenseMatrix(A)
    n=A.rows
    if n==0:return s.Integer(1)
    if n==2:return A[0,1]
    i=next((i for i in range(1,n) if A[0,i]),None)
    if i is None:return s.Integer(0)
    if i!=1:
        A.row_swap(1,i); A.col_swap(1,i)
    v=A[0,1]
    rest=s.Matrix(n-2,n-2,lambda a,b:A[a+2,b+2]-(A[0,a+2]*A[1,b+2]-A[0,b+2]*A[1,a+2])/v)
    return (-1 if i!=1 else 1)*v*pf(rest)

def skew(seed):
    return s.Matrix(8,8,lambda i,j:0 if i==j else (1 if i<j else -1)*((min(i,j)+1)*(max(i,j)+seed)+((min(i,j)+max(i,j))%3)))
G=skew(2)
Y=s.Matrix(8,8,lambda i,j:3*(i==j)+(i+1)*(j+2)%7)
DG=skew(4)
DY=s.Matrix(8,8,lambda i,j:(i-j)**2%5)
DB=skew(3)
assert G.det()!=0 and Y.det()!=0
S0=Y.T*G.inv()*Y
M=G.row_join(Y).col_join((-Y.T).row_join(s.zeros(8)))
assert pf(M)==Y.det()==pf(G)*pf(S0)
t=s.symbols('t')
# First-order arbitrary variations from the skew-Pfaffian differential identity.
D=DG.row_join(DY).col_join((-DY.T).row_join(DB))
zero=s.zeros(8)
Minv=zero.row_join(-Y.T.inv()).col_join(Y.inv().row_join(S0.inv()))
assert Minv*M==s.eye(16)
res=s.trace(Minv*D)/2
assert res==s.trace(Y.inv()*DY)+s.trace(S0.inv()*DB)/2
assert s.trace(Minv*DG.row_join(zero).col_join(zero.row_join(zero)))==0
assert pf((G+DG).row_join(Y).col_join((-Y.T).row_join(zero)))==pf(M)
# Full non-aligned finite matrix check.
G1=G+DG/13;Y1=Y+DY/11;B1=DB/17
M1=G1.row_join(Y1).col_join((-Y1.T).row_join(B1))
assert G1.det()!=0
assert pf(M1)==pf(G1)*pf(B1+Y1.T*G1.inv()*Y1)

alpha,c,l,h=s.symbols('alpha c l h')
ratio=((1+c*h)**2+l*h*(1+alpha*h))**4
assert s.diff(ratio,h).subs(h,0)==8*c+4*l

# Even/odd congruence with an independent signed block fixture.
UB=s.Matrix([[2,1],[0,3]])
UF=s.Matrix([[3,1],[0,2]])
KB=s.diag(5,7); KF=s.Matrix([[0,11],[-11,0]])
KBP=UB.T*KB*UB;KFP=UF.T*KF*UF
res=(pf(KFP)/pf(KF))/s.sqrt(KBP.det()/KB.det())
assert res==UF.det()/UB.det()
assert res*UB.det()/UF.det()==1

# Opposed boundary Hessian and periodic images; free DD geometric source.
x=s.symbols('x0:6',real=True);h6=sum(z*z for z in x)
F=h6**-2
per=s.simplify(-s.diff(F,x[0],2))
off=s.simplify(-s.diff(F,x[0],x[1]))
assert s.simplify(per-(4*h6**-3-24*x[0]**2*h6**-4))==0
assert s.simplify(off+24*x[0]*x[1]*h6**-4)==0
assert s.simplify(sum(-s.diff(F,z,2) for z in x))==0
assert s.simplify(sum(-s.diff(h6**-1,z,2) for z in x)-4*h6**-2)==0
rho=s.symbols('rho',positive=True)
# m != 0 same image formula, evaluate m=1 plus mirrored image; sum powers ζ(6).
for j in range(6):
    img=-s.diff(F,x[j],2)
    diag=img.subs({x[i]:rho if i==5 else 0 for i in range(6)})
    assert s.simplify(2*s.zeta(6)*diag-(8 if j<5 else -40)*s.zeta(6)/rho**6)==0
print('Fresh BV review: general nonaligned Pfaffian slope, graded congruence, exact DD marked tensor and periodic image components PASS')
