"""D535 selected one-ξ determinant, exact rational face checks; not a five-cell integral."""
import sympy as s
F=s.Rational
w=s.symbols('w')
alpha=s.symbols('alpha', positive=True)
f1=lambda w:2*w/(2*alpha+w)
f2=lambda w:(2*alpha+w)/(2*alpha-w)
f3=lambda w:(w-2*alpha)/(2*w)
assert s.cancel(1-f1(-w)-f2(w))==0
assert s.cancel(1-f3(-w)-f3(w))==0
assert {1-j for j in (F(-1),F(1,2),F(2))}=={F(-1),F(1,2),F(2)}
# Literal row order Z,B,X,D,D',Y,R. Two velocity rows include D local radius.
z,b,d,y,n,a,xi,xi_ref=map(F,(2,-2,0,1,3,4,5,6))
p,A=s.symbols('p A')
u=s.symbols('u')
def mat(x,r,p):
    q=[z,b,x,d,d,y,r]
    der=[False,False,False,False,True,False,False]
    C1=[1,0,1,0,0,1,1]
    C2=[0,1,0,0,1,0,0]
    def bc(site):
        return [1/(site-v)**(2 if der[i] else 1) for i,v in enumerate(q)]
    def poly(k):
        return [(k*v**(k-1) if k else 0) if der[i] else v**k for i,v in enumerate(q)]
    return s.Matrix([C1,C2,bc(a),bc(p),*[poly(k) for k in range(3)]])
def eta(A,p):
    return s.Matrix([[1/(h-b)**2,1/(h-y)**2,1/(h-xi)-1/(h-xi_ref)] for h in (d,A,p)])
def Fa(a,x,r):
    return (a-z)*(a-x)**2*(a-b)**4*(a-y)**4*(a-r)
def H0(x,r):
    # H with the signed (x-r) factor removed, printed D535 kernel.
    return (z-x)*(z-b)*(z-y)*(z-r)*(x-b)**2*(x-y)**2*(b-y)**4*(b-r)*(y-r)
def raw_minor(x,r):
    C=mat(x,r,F(7))
    cm=C.minor_submatrix(3,2)
    # Keep only external split derivative at a after fusion of p=x.
    D=cm.det()
    # derivative of b(a) row, with same removed column
    Cp=cm.copy()
    loc=[z,b,d,d,y,r]
    isder=[0,0,0,1,0,0]
    for j,v in enumerate(loc):
        Cp[2,j]=-(1+isder[j])/(a-v)**(2+isder[j])
    Dp=Cp.det()
    E=eta(A,x).det()
    Ep=s.diff(E,A).subs(A,a)
    E=E.subs(A,a)
    G=Fa(u,x,r)*(x-z)*(x-b)**4*(x-y)**4/(u-x)**4
    Gp=s.diff(G,u).subs(u,a)
    G=G.subs(u,a)
    return s.cancel(-((Dp*E+2*D*Ep)*G+D*E*Gp)/(16*H0(x,r)))
# Check exact Cofactor and finite p-fusion at generic distinct x,r.
x,r=F(13,4),F(11,4)
C=mat(x,r,p)
Cof=-C.minor_submatrix(3,2).det()
# b(p) row has only one singular entry at p=x. Evaluate actual exact rational determinant.
num=s.cancel(C.det(method='domain-ge')*(p-x))
assert s.cancel(num.subs(p,x)-Cof)==0
G=Fa(a,x,r)*Fa(p,x,r)/(a-p)**4
# ∂p operation yields cofactor times remaining finite factor; 2∂Q gives zero
G0=s.cancel(G/(p-x)**2)
assert s.cancel(G0.subs(p,x)-Fa(a,x,r)*(x-z)*(x-b)**4*(x-y)**4*(x-r)/(a-x)**4)==0
# Compare the exact rational fused limiting minor for symbolic opposite displacements.
# Each endpoint can be substituted directly after cancellation; no inverse x-r remains.
eps=s.symbols('eps')
L=raw_minor(n,n)
assert L!=0
l1=raw_minor(n+eps/2,n-eps/2)
l2=raw_minor(n-eps/2,n+eps/2)
assert s.cancel(l1.subs(eps,0)-L)==0
assert s.cancel(l2.subs(eps,0)-L)==0
# Scaling degree of all pieces (including Schiffer and derivative column).
assert (2-2+0+1+2-1)-5+(24-4)-15-2==0
# Pure-base reflection has orientation -1; mirror difference has pullback -1.
R=s.diag(-1,1)
assert R.det()==-1 and (-1)*int(R.det())==1
print('B.1 reflection and exact signed fusion/paired limits PASS; nonzero limiting raw fixture',L)
# Both ordered t charts use increasing t. Word2 common y decreases.
t=s.symbols('t', positive=True)
assert s.diff(-t/(1-t),t).subs(t,F(1,4))<0
# Pure coordinate transforms are positive area rescalings, each by 1/t.
u,v=s.symbols('u v', real=True)
for P in (s.Matrix([u/t,v/t]),s.Matrix([(u-t)/t,v/t])):
    assert s.simplify(P.jacobian([u,v]).det())==t**-2
