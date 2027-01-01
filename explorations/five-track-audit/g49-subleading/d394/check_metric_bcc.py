"""Exact free metric gluing and common tangent-null gauge checks.

The geodesic identities follow analytically from invariance of the isotropic
plane; the degree-two/three checks here are local cross-checks.
"""
import sympy as s

I = s.I
n, d = 4, 6
E = s.eye(n+d)
Id = s.eye(d)
It = s.eye(n)
l = s.Matrix([1,I,0,0])
m = s.Matrix([0,0,1,I])
u = s.Matrix([1,-I,0,0])/2
v = s.Matrix([0,0,1,-I])/2
pn = s.Matrix([1,0,0,0,0,0])
kn = s.Matrix([1,1,0,0,0,0])
L = l.col_join(s.zeros(d,1))
M = m.col_join(s.zeros(d,1))
p = (u-l/2).col_join(pn)
k = (v-m).col_join(kn)
assert p.dot(p)==k.dot(k)==L.dot(L)==M.dot(M)==L.dot(M)==0
assert p.dot(L)==k.dot(M)==1 and k.dot(L)==p.dot(M)==0
H = E-p*L.T-L*p.T
J = E-k*M.T-M*k.T
x,y=s.symbols('x y')
V=x*H+y*J

def zmat(A):
    return A.applyfunc(s.simplify)==s.zeros(*A.shape)

def trunc(A, deg=3):
    return A.applyfunc(lambda a: sum(c*x**i*y**j for (i,j),c in s.Poly(s.expand(a),x,y).terms() if i+j<=deg))

# affine deformation, direct symbolic Schur complement + gluing
G=E+V
A=G[:n,:n]; B=G[:n,n:]; C=G[n:,n:]
Ai=A.inv()
assert zmat(B.T*Ai*B)
assert zmat(C-B.T*Ai*B-(1+x+y)*Id)
assert s.factor(A.det()-(1+x)**2*(1+y)**2)==0

# actual mixed open boundary projectors: D(-1) reflection -I, D3 2P-I
P=s.zeros(n+d);P[:n,:n]=It;P[:n,n:]=Ai*B
R3=2*P-E
rel=-R3
assert zmat(P*P-P)
assert zmat(P.T*G-G*P)
assert zmat(rel*rel-E)
assert s.simplify(s.trace(rel))==d-n  # exactly four -1 (ND) and six +1 (DD)

# geodesic, direct finite Taylor check of exp(V), through degree three
Gexp=E+V+V**2/2+V**3/6
Aexp=Gexp[:n,:n]; Bexp=Gexp[:n,n:]; Cexp=Gexp[n:,n:]
W=Aexp-It
Aexpinv=trunc(It-W+W**2-W**3)
assert trunc(Aexp*Aexpinv-It)==s.zeros(n)
assert s.simplify(trunc(Bexp.T*Aexpinv*Bexp))==s.zeros(d)
assert s.simplify(Cexp-(1+x+y+(x+y)**2/2+(x+y)**3/6)*Id)==s.zeros(d)
# determinant by induced action on the null plane (and its bilinear dual)
assert zmat(H[:n,:n]*l) and zmat(J[:n,:n]*m)
assert zmat(H[:n,:n]*m-m) and zmat(J[:n,:n]*l-l)
assert zmat(H[n:,:n]*l) and zmat(J[n:,:n]*m)
assert zmat(H[n:,:n]*m) and zmat(J[n:,:n]*l)

# tangential geodesic Hessian does depend on normal blocks:
K=(H[:n,n:]*J[n:,:n]+J[:n,n:]*H[n:,:n])/2
assert K==(pn.dot(kn))*(l*m.T+m*l.T)/2
assert s.trace(K)==0 and not zmat(K)
assert s.simplify(s.trace(K*K))==0
F=s.zeros(n)
F[0,1]=F[1,2]=1
F[1,0]=F[2,1]=-1
assert s.simplify(s.trace(K*F*F.T)) == -1
# metric-dependent Maxwell kinetic variation from this component alone.
eps=s.symbols('eps')
Ainv=It-eps*K  # exact (K^2=0)
assert zmat(K*K)
metric_expr=s.trace(Ainv*F*Ainv*F.T)/4
assert s.simplify(s.diff(metric_expr,eps).subs(eps,0))==s.Rational(1,2)

# Full induced geodesic metric vs geodesic formed in the tangent block:
# their difference is exactly an isotropic-plane shear (test at cubic order).
T=V[:n,:n]
A0=It+T+T**2/2+T**3/6
A0inv=It-T+T**2/2-T**3/6
D=Aexp-A0
N=trunc(A0inv*D)
assert trunc(N*N)==s.zeros(n)
assert trunc(A0*N-N.T*A0)==s.zeros(n)
assert trunc(N*l)==s.zeros(n,1) and trunc(N*m)==s.zeros(n,1)
S=It+N/2
assert trunc(S.T*A0*S-Aexp)==s.zeros(n)
assert s.simplify(s.trace(N))==0

# Independent prior-worldsheet benchmark: GKC (0811.3149), eq. (3.26)
nu,delta=s.symbols('nu delta', positive=True)
theta=s.pi*nu
finite=s.series(-s.cos(-theta+delta*(2*nu-1))/(2*s.sin(delta))
                +s.cos(theta)/(2*delta),delta,0,1).removeO()
assert s.simplify(finite+(2*nu-1)*s.sin(theta)/2)==0
assert finite.subs(nu,s.Rational(1,2))==0

# Generic off-diagonal linear metric mark, without shared null plane:
B1=s.zeros(n,d);B2=s.zeros(n,d)
B1[0,0]=1;B2[0,1]=1
Glin=E.copy();Glin[:n,n:]=x*B1+y*B2;Glin[n:,:n]=(x*B1+y*B2).T
S=Glin[n:,n:]-Glin[n:,:n]*Glin[:n,n:]
mixed=S.diff(x,y).subs({x:0,y:0})
assert mixed==-(B1.T*B2+B2.T*B1)
assert mixed[0,1]==-1
print('common null plane affine and geodesic stretch: exact checks pass')
print('relative reflection squares to I, four ND directions')
print('geodesic mixed tangent-only kinetic variation = 1/2, scalar cross trace 0')
print('generic non-null off-diagonal marks: nonzero Schur mixed Hessian')
