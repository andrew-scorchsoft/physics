"""D371 exact rotation and ADHM checks. Python 3, SymPy."""
from itertools import combinations, product
import sympy as s

I, root, vec = s.I, s.sqrt, s.Matrix
tau = [vec([[0,1],[1,0]]),vec([[0,-I],[I,0]]),s.diag(1,-1)]
sigma = [I*m for m in tau]+[s.eye(2)]
R = [-1,1,-1]  # rotate SWY triplet to g49-finite-fi sampler order
eta = [vec(4,4,lambda m,n:
       R[a]*s.trace(sigma[m].H*sigma[n]*tau[a])/(2*I)) for a in range(3)]
def dot(a,b): return (a.T*b)[0]
def E(f): return sum((f[a]*eta[a] for a in range(3)),s.zeros(4))
for i,j in product(range(3),repeat=2):
    assert eta[i]*eta[j]==-int(i==j)*s.eye(4)-E(vec([s.LeviCivita(i,j,k) for k in range(3)]))

def ADHM(a,w):
    X,Y = a[3]+I*a[2],a[1]-I*a[0]
    u,j = w[0,:].T, w[1,:].conjugate()
    h = X*Y-Y*X+u*j
    W = [w.T*m.T*w.conjugate() for m in tau]
    assert (W[0]-I*W[1])/2 == u*j
    T=vec([s.trace(c) for c in W])
    P=vec(3,4,lambda i,m:s.trace(W[i]*a[m]))
    D=P*P.T
    H=vec(3,3,lambda i,k:(P[(i+1)%3,:]*eta[k]*P[(i+2)%3,:].T)[0])
    L=dot(T,T)*s.trace(D)-dot(T,(D+2*H)*T)
    U=s.trace(w*w.H)
    assert s.expand(U**2-dot(T,T)-4*(w*w.H).det())==0
    for B in (X,Y):
        assert s.expand(s.trace(B*h)-(j*B*u)[0])==0
    return T,P,L,X,Y,h

a=[sum((s.Symbol(f'a{m}{i}',real=True)*tau[i] for i in range(3)),s.zeros(2))
   for m in range(4)]
q,j=s.symbols('q j',real=True)
T,P,L,X,Y,h=ADHM(a,s.diag(q,j))
norm=lambda z:z*z.conjugate()
assert s.expand(L-4*T[2]**2*sum(norm(s.trace(B*h)) for B in (X,Y)))==0
assert s.expand(L-T[2]**2*(P[0,:].T-eta[2]*P[1,:].T).dot(P[0,:].T-eta[2]*P[1,:].T))==0
print('Exact polynomial square and two trace identities passed')

# Colour-free form in the trace frame. Z = J a I is any complex vector.
rX=vec(s.symbols('r0:4',real=True))
iX=vec(s.symbols('z0:4',real=True))
Z=rX+I*iX
assert (dot(rX,rX)+dot(iX,iX)+2*(rX.T*eta[2]*iX)[0]
        -norm(Z[3]+I*Z[2])-norm(Z[1]-I*Z[0])).expand()==0
print('Colour-independent square passed.')

# Rotate back to SWY axes for the null-spinor calculation.
eta=[R[i]*s.diag(1,1,1,-1)*e*s.diag(1,1,1,-1) for i,e in enumerate(eta)]
Matrix,zeros,symbols=vec,s.zeros,s.symbols
def pair(u,v):
    return Matrix([(u.T*M*v)[0].expand() for M in eta])
# Several noncollinear null momentum configurations with integer components.
for p,q in [(1,2),(5,3),(6,5)]:
 z=p*p+q*q
 k=[Matrix(a) for a in [(0,0,z,I*z),(0,0,-z,I*z),(2*p*q,0,p*p-q*q,-I*z),(-2*p*q,0,-p*p+q*q,-I*z)]]
 assert sum(k,zeros(4,1))==zeros(4,1)
 assert all(dot(v,v)==0 for v in k)
 v=[pair(Matrix([0,1,0,0]),v) for v in k]
 assert all(dot(u,u)==0 for u in v)
 g1,g2,h1,h2=symbols('g1 g2 h1 h2')
 a=b=0
 for i,j in combinations(range(4),2):
  u,w=v[i],v[j]
  t,x=[v[l] for l in range(4) if l not in (i,j)]
  L=pair(k[i],k[j]);d=dot(k[i],k[j])
  assert (dot(u,w)*L-d*u.cross(w)).expand()==zeros(3,1)
  a+=d*(g1*dot(u,w)*dot(t,x)+g2*(dot(u,t)*dot(w,x)+dot(u,x)*dot(w,t)))
  a+=h1*dot(L,u.cross(w))*dot(t,x)+h2*(dot(L,t)*dot(u.cross(w),x)+dot(L,x)*dot(u.cross(w),t))
  b+=d*dot(u,w)*dot(t,x)
 assert b!=0
 assert (a-b*(g1-g2-h1-4*h2)).expand()==0
print('Exact null kinematics and projected pair sum passed.')

# Keep the nine traceless real normals, including both parts of H.
t,v,rho,zeta,C = symbols('t v rho zeta C',positive=True)
X=vec([[0,v],[t,0]])
assert sum(norm(s.trace(X*m)) for m in tau).expand()==2*(t*t+v*v)
density=12*zeta**4/rho**9
mean=lambda f:s.integrate(density*f,(rho,root(zeta),s.oo))
assert mean(1)==s.Rational(3,2)
assert mean(2*zeta+rho**2)/(mean(1)*2*zeta)==s.Rational(5,3)
print('Normal covariance and noncompact radial integral passed')
