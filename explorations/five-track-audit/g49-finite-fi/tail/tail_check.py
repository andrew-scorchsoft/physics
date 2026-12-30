"""Independent checks for the pivot, Pfaffian support and compact coefficient."""
from pathlib import Path
import hashlib
import numpy as np
import scipy
import sympy as sy
from sympy import I, Matrix, diag, eye, sqrt, simplify, factor, pi
R=Path(Path(__file__).resolve().parents[4])
src=(R/'papers/gravity/gravity-49/reviews/audit-v4/newmc.py').read_bytes()
assert hashlib.sha256(src).hexdigest()=='d2703ca78c5d32669fe6c4fc4f214390005bdaa446c8485de59a67f60062b11b'
ns={}
exec(src.decode().split('eye = np.eye(44)')[0],ns)
print('numpy scipy sympy',np.__version__,scipy.__version__,sy.__version__)
# Polarisation of actual quadratic map on every pure and mixed coefficient.
def explicit(x):
    a,h,w=ns['split'](x)
    A=np.einsum('mt,tij->mij',a,ns['T'][:3])
    out=[]
    for i,sgn in enumerate((1,-1,1)):
        j,k=(i+1)%3,(i+2)%3
        P=sgn*2j*(A[i]@A[3]-A[3]@A[i]-A[j]@A[k]+A[k]@A[j])
        W=w.T@(ns['T'][i].T*np.sqrt(2))@w.conj()
        out.append(np.einsum('tij,ji->t',ns['T'],P+W))
    return np.asarray(out)
basis=np.eye(44)[np.r_[0:12,36:44]]
err=max(np.max(abs(explicit(x)-4*ns['quad'](x)[:24].view(complex).reshape(3,4))) for j,e in enumerate(basis) for x in [e]+[e+f for f in basis[:j]])
print('moment check on 210 vectors, max error',err)
assert err<1e-13
# Symbolic assembly of sampler's P from the z spinor for every pivot.
epsilon=Matrix([[0,1],[-1,0]])
tau=[Matrix([[0,1],[1,0]]),-I*epsilon,diag(1,-1)]
T=[g/sqrt(2) for g in tau+[eye(2)]]
def br(x,y):return x*y-y*x
d=sy.symbols('d:4',real=True)
b=sy.symbols('b:4')
A=[Matrix([[u,j],[j.conjugate(),-u]]) for u,j in zip(d,b)]
Z=[A[3]+I*A[2],A[1]+I*A[0]]
P=[sum((g[l,j]*br(Z[j],Z[l].H) for j in range(2) for l in range(2)),sy.zeros(2)) for g in tau]
for i,sgn in enumerate((1,-1,1)):
    Q=sgn*2*I*(br(A[i],A[3])-br(A[(i+1)%3],A[(i+2)%3]))
    assert all(sy.expand(z)==0 for z in P[i]-Q)
for p in range(4):
    remaining=[z for j,z in enumerate(b) if j!=p]
    off=Matrix([g[0,1].subs(b[p],0) for g in P])
    B=off.jacobian(remaining)
    assert all(sy.expand(x)==0 for x in off-B*Matrix(remaining))
    N=sum(x*x for x in d)
    assert factor(B.det()**2+4**6*d[p]**2*N**2)==0
    u=sy.symbols('u')
    assert factor((u*eye(3)-B.H*B).det()-(u-16*d[p]**2)*(u-16*N)**2)==0
    print('pivot',p+1,'complex determinant',factor(B.det()),'singular values verified')
# All row entries: a diagonal can only touch two off-diagonal adjoints.
# A diagonal theta can only see an off-diagonal boson and off-diagonal adjoint.
def row(i):
    if i<24:return 't' if i%3==2 else 'o'
    if i<56:return ['o','o','d','z'][i%4]
    return 'f'
counts={r:sum(row(i)==r for i in range(72)) for r in 'todzf'}
assert counts==dict(t=8,o=32,d=8,z=8,f=16)
entries=0
for k,e in enumerate(np.eye(44)):
    F=ns['linear'](e)
    for i,j in zip(*np.where(np.triu(abs(F)>1e-12,1))):
        entries+=1
        x,y=row(i),row(j)
        pair={x,y}
        if k<36:
            col=k%3 if k<12 else k%4
            if col==3:assert pair=={'f'}
            if pair!={'f'}:assert 'o' in pair and 'z' not in pair
            if 't' in pair or 'd' in pair:assert 'o' in pair and col<2
            if k<12 and col==2:assert pair=={'o'}
        else:
            assert y=='f' and x in 'odz'
            if x in 'dz':assert k%2==j%2
print('linear support check',entries,'upper-triangular terms',counts)
classes=[]
for n in range(9):
    for f in range(n+1):
        if (n-f)%2:continue
        B=8+n
        W=16-n+f
        U=(24-n-f)//2
        V=(n-f)//2
        near=11-18-B+U+V
        y=-8-W+V
        far=11-18-B+U+6+y
        classes.append((near,y,far))
print('fixed C classes',len(classes),'worst exponents near, y, far',tuple(map(max,zip(*classes))))
assert tuple(map(max,zip(*classes)))==(-3,-12,-21)
# Exact complementary-minor method in spin-major order, no fermion pivots.
v,t,q=sy.symbols('v t q',real=True)
z=t**2-v**2
X=Matrix([[0,v],[t,0]])
w=Matrix([q,0])
def ad(H):return Matrix(3,4,lambda i,j:(T[i]*br(H,T[j])).trace())
def cof(B):
    col=Matrix([(-1)**k*factor(B.extract([j for j in range(5) if j!=k],range(4)).det()) for k in range(5)])
    assert all(sy.expand(x)==0 for x in B.T*col)
    return col
p=cof((-ad(X)).col_join(Matrix.hstack(*[-g*w for g in T])))
r=cof((-ad(X.T)).col_join(Matrix.hstack(*[g.T*w for g in T])))
print('cofactors',p.T,r.T)
assert all(x==0 for x in list(p[3:])+list(r[3:]))
coeff=[factor(-2*(p[:3,:].T*ad(g)[:,:3]*r[:3,:])[0]) for g in T]
assert coeff[:2]==[0,0] and coeff[3]==0
assert sy.expand(coeff[2]+4*sqrt(2)*q**4*t**2*z)==0
print('compressed transverse coefficients',coeff)
# λ block sign and residual 4+4 block sign.
assert (-1)**(32*31//2 + 4*3//2)==1
c=sy.symbols('c:6',real=True)
# Construct the transverse 4x4 directly, using rounded exact Gaussian units only.
def gi(z):
    a,b=round(z.real),round(z.imag)
    assert z==a+1j*b
    return a+I*b
W=sum((u*Matrix(4,4,lambda i,j:gi(g[i,j])) for u,g in zip(c,ns['S'])),sy.zeros(4))
assert factor(W.det()-sum(u**2 for u in c)**2)==0
# Single-colour Gram evaluated as squared norm with generic real coordinates.
x=sy.symbols('x:4',real=True)
g=sum((u*h for u,h in zip(x,T)),sy.zeros(2))
V=br(g,X)
mass=sy.expand((V.H*V).trace()+((g*w).H*(g*w))[0]).subs(q**2,2*z)
L=sy.hessian(mass,x)/2
dL=factor(L.det())
ratio=factor((coeff[2].subs(q**4,(2*z)**2)/dL)**4*48*(L.inv()[2,2]/2)**2)
assert factor(ratio-192*z**4/(t**2+v**2)**6)==0
print('Gaussian ratio',ratio)
# Second delta method independent of the quotient metric.
a,b,c,d,h,j,s=sy.symbols('a b c d h j s')
U=Matrix([[a,b],[t,-a]])
Y=Matrix([[c,d],[s,-c]])
F=br(U,Y)+w*Matrix([[h,j]])
J=Matrix(list(F)).jacobian([h,j,c,d])
assert factor(J.det()**2-4*q**4*t**4)==0
print('complex Jacobian',factor(J.det()))
H,T0=sy.symbols('H T0',positive=True)
delta=2**(-sy.Integer(8))*4/4*pi**2/(2*H)/2/(4*H*T0**2)*pi/T0**2*2*pi**2*T0**3
assert simplify(delta-pi**5/(2**11*H**2*T0))==0
ratio=192*H**4/(2*T0**2-H)**6
dL=8*T0**2*H**2*(2*T0**2-H)
density=factor(delta*ratio*dL*(16*pi)**6*16*pi**12/(2**23*pi**23))
assert simplify(density-24*T0*H**4/(2*T0**2-H)**5)==0
assert simplify(density-sy.diff(-3*H**4/(2*(2*T0**2-H)**4),T0))==0
print('delta, final radial density and bulk',delta,density,sy.Rational(3,2))
