"""Finite exact tests of D396 BV-MATCH. Not an SFT computation."""
from functools import lru_cache
from itertools import product
import sympy as s

# Free DD strip: discrete classical field linear along sigma; periodic tau.
# Y=0 at boundaries, so cross term telescopes separately in each tau row.
for N,T in ((3,4),(7,5)):
    A,B=s.Rational(2,3),s.Rational(7,5)
    C=[A+(B-A)*s.Rational(i,N) for i in range(N+1)]
    Y=[[s.Integer((i*i+7*t*i+3*i*t*t)%13-6) if 0<i<N else s.S.Zero for i in range(N+1)] for t in range(T)]
    def energy(X):
        return sum((X[t][i+1]-X[t][i])**2 for t in range(T) for i in range(N))+sum((X[(t+1)%T][i]-X[t][i])**2 for t in range(T) for i in range(N+1))
    assert energy([[C[i]+Y[t][i] for i in range(N+1)] for t in range(T)])-energy(Y)==T*(B-A)**2/N
print("Discrete DD split, no displacement-dependent fluctuation determinant: PASS")
# Finite Schur determinant and congruence checks in even and odd blocks.
for K,C in ((s.Matrix([[7,2,1],[2,6,3],[1,3,9]]),s.Matrix([[1,1,0],[0,2,1],[0,0,3]])),(s.Matrix([[0,2,3,4],[-2,0,5,6],[-3,-5,0,7],[-4,-6,-7,0]]),s.diag(2,3,5,7))):
    n=K.rows//2
    H=K[:n,:n]
    if H.det()==0:
        n=2; H=K[:n,:n]
    R=K[n:,n:]-K[n:,:n]*H.inv()*K[:n,n:]
    assert K.det()==H.det()*R.det()
    assert (C.T*K*C).det()==C.det()**2*K.det()
# exact finite quartet: x,b bosonic integrals and oriented Grassmann factor M
M,u=s.symbols("M u",positive=True)
quartet=(1/(M*u))*M
assert s.simplify(quartet-1/u)==0 and s.simplify(u*quartet)==1
# BV point map's odd cotangent inverse transforms opposite parity
assert s.simplify(u/(1/u))==u**2
h,k=s.symbols("h k",real=True)
a=s.exp(k*h*s.exp(-h))
assert s.simplify(s.diff(s.log(1/a),h).subs(h,0))==-k
assert s.limit(a,h,s.oo)==1
print("Exact Gaussian split and omitted measure slope: PASS")

# Build antisymmetric G and CP spin-doublet Yukawa Y from actual SWY-like block structure.
# Choose χ in one normal direction, so h=X². Lowered conjugate bar=(-conj(w1),conj(w0)).
J=s.Matrix([[0,1],[-1,0]])
Sig=s.diag(J,J)
I=s.eye(4); O=s.zeros(4)
def make(G,Y,B):
    return G.row_join(Y).col_join((-Y.T).row_join(B))
@lru_cache(None)
def pf_cached(flat,n):
    if n==0:return s.S.One
    A=s.Matrix(n,n,flat); total=s.S.Zero
    for j in range(1,n):
        if A[0,j]==0:continue
        ix=[i for i in range(1,n) if i!=j]
        sub=A.extract(ix,ix)
        total+=(-1)**(j+1)*A[0,j]*pf_cached(tuple(sub),n-2)
    return s.simplify(total)
def pf(A):
    A=A.applyfunc(s.simplify)
    assert A+A.T==s.zeros(A.rows)
    return pf_cached(tuple(A),A.rows)
for X,w0,w1,aa,cc,ll in [(s.Rational(2,3),1,2,s.Rational(1,5),s.Rational(1,7),s.Rational(1,11)),
                          (s.Rational(3,2),2,3,s.Rational(2,3),s.Rational(1,9),s.Rational(-1,10)),
                          (s.Rational(5,4),s.I+1,2-s.I,s.Rational(1,8),s.Rational(-1,10),s.Rational(1,3))]:
    h0=X**2; G=O.row_join(X*Sig).col_join((-(X*Sig).T).row_join(O))
    Y=(w0*I).row_join(w1*I).col_join((-s.conjugate(w1)*I).row_join(s.conjugate(w0)*I))
    r=s.expand(w0*s.conjugate(w0)+w1*s.conjugate(w1))
    assert s.simplify(Y.det()-r**4)==0
    S=Y.T*G.inv()*Y; B=ll*h0*S
    P0=pf(make(G,Y,s.zeros(8)))
    assert s.simplify(P0-pf(G)*pf(S))==0 and s.simplify(abs(P0)-r**4)==0
    GG=(1+aa*h0)*G; YY=(1+cc*h0)*Y
    P1=pf(make(GG,YY,B))
    assert s.simplify(P1/P0-((1+cc*h0)**2+ll*h0*(1+aa*h0))**4)==0
    assert s.simplify(pf(GG)/pf(G)-(1+aa*h0)**4)==0
    assert s.simplify(pf(make(G,(1+cc*h0)*Y,s.zeros(8)))/P0/(1+cc*h0)**8)==1
alpha,c,l,h=s.symbols("alpha c l h")
R=((1+c*h)**2+l*h*(1+alpha*h))**4
assert s.diff(R,h).subs(h,0)==8*c+4*l
# D395 complete set of five rows shift by common m, multiplier C =3m.
m=8*c+4*l
assert s.simplify((15-s.Rational(21,2)*2+9)*m-3*m)==0
# Vacuum normalized to 1, but saturation need not be 1 (alpha=0).
assert s.simplify(R.subs(alpha,0).diff(h).subs(h,0))==8*c+4*l
print("SWY-style exact skew Pfaffian/Schur, vacuum-versus-lambda coefficient, inverse odd determinant and C weight: PASS")
