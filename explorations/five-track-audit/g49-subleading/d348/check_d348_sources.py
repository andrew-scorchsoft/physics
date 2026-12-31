"""Exact retained-Hessian and Pfaffian checks; not a string amplitude."""
import sympy as s
A,B,x,y = s.symbols('A B x y',positive=True)
u=s.symbols('u0:4',real=True)
v=s.symbols('v0:6',real=True)
rho=sum(z*z for z in u); h=sum(z*z for z in v)
V=A*rho**2+B*h*rho
H=s.hessian(V,u+v).subs(dict(zip(u+v,(x,0,0,0,y,0,0,0,0,0))))
for i in (1,2,3): assert s.expand(H[i,i]-(4*A*x*x+2*B*y*y))==0
for i in (5,6,7,8,9): assert H[i,i]==2*B*x*x
R=H.extract([0,4],[0,4])
assert s.expand(R.det()-12*B*x*x*(2*A*x*x-B*y*y))==0
assert R.subs({A:1,B:1,x:1,y:2}).det()<0
# Curved gauge orbit: second derivative of V along the orbit = 0.
J=s.Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
U=s.Matrix([x,0,0,0])
orbit=J*U
grad=s.Matrix([s.diff(V,z) for z in u]).subs(dict(zip(u+v,(x,0,0,0,y,0,0,0,0,0))))
assert s.expand((orbit.T*H[:4,:4]*orbit)[0]-(U.T*grad)[0])==0
# Hopf push-forward normalization tested by Gaussian.
r=s.symbols("r",positive=True)
assert s.integrate(2*s.pi**2*r**3*s.exp(-r*r),(r,0,s.oo))==s.pi**2
assert s.integrate(s.pi**2*r*s.exp(-r),(r,0,s.oo))==s.pi**2
# Exact Pfaffian for arbitrary random integer C, D: two equal blocks.
import random
rng=random.Random(348)
def pf(M):
    n=M.rows
    if n==0: return s.Integer(1)
    return sum((-1)**(j+1)*M[0,j]*pf(M.extract([k for k in range(1,n) if k!=j],[k for k in range(1,n) if k!=j])) for j in range(1,n) if M[0,j]!=0)
for n in (1,2,3,4,8):
    X=s.Matrix(n,n,lambda i,j:rng.randrange(-3,4))
    C=X-X.T
    D=s.Matrix(n,n,lambda i,j:rng.randrange(-3,4))
    K=C.row_join(D).col_join((-D.T).row_join(s.zeros(n)))
    assert pf(K)==(-1)**(n*(n-1)//2)*D.det()
# Fixed-stub derivative integral at positive level.
N,h0,stub=s.symbols('N h0 stub',positive=True)
f=s.exp(-stub*(N+h0))/(N+h0)
for m in range(7):
    expected=(-1)**m*s.exp(-stub*(N+h0))*sum(s.factorial(m)/s.factorial(m-j)*stub**(m-j)/(N+h0)**(j+1) for j in range(m+1))
    assert s.simplify(s.diff(f,h0,m)-expected)==0
print('D348: ground Hessian, signed Pfaffian and 7 strip derivatives pass')
