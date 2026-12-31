"""Finite algebra checks for D308 tachyon rank obstruction (not a string integral)."""
import sympy as s
import numpy as np
from itertools import permutations
from math import pi
I=s.I
S=[s.eye(2),s.Matrix([[0,-I],[-I,0]]),s.Matrix([[0,-1],[1,0]]),s.diag(-I,I)]
assert all(s.trace(S[a].H*S[b])==2*(a==b) for a in range(4) for b in range(4))
triple=sum(s.LeviCivita(i,j,l)*s.trace(S[i]*S[j]*S[l]) for i,j,l in permutations(range(1,4)))
assert triple==-12
print("SU(2) oriented three-form numerator:",triple,"; winding:",triple/12)

def delta(k, positions, H, x):
    A=s.zeros(2*k,2*k)
    for a in range(4):
        A+=s.kronecker_product(s.diag(*[p[a]-x[a] for p in positions]),S[a])
    return H.col_join(A)

for k in (3,5,7):
    p=[(j,j*j,0,1-j) for j in range(k)]
    H=s.Matrix([[j+1+I*(j%2) for j in range(2*k)]])
    for x in p:
        A=delta(k,p,H,x)
        assert A.rank()==2*k-1
        v=A.nullspace()[0]
        y=[x[a]+[s.Rational(1,7),s.Rational(2,9),0,0][a] for a in range(4)]
        Ay=delta(k,p,H,y)
        assert s.simplify((v.H*Ay.H*Ay*v)[0] - sum((y[a]-x[a])**2 for a in range(4))*(v.H*v)[0])==0
    print(f"k={k}, {k} distinct points have rank {2*k-1}; exact kernel-vector slope 1")

k=4
p=[(0,0,0,0)]*3+[(1,2,3,4)]
H=s.Matrix([[1+j for j in range(2*k)]])
A=delta(k,p,H,p[0])
assert A.rank()==2*k-5
assert delta(k,p,s.zeros(1,2*k),p[0]).rank()==2*k-6
print("k=4 triple coincidence: nullity 5 for nonzero H, 6 for H=0.")
# Independent finite numeric check, noncommuting Phi; exterior lower bound.
rng=np.random.default_rng(20261231)
for k in (3,5):
    P=[]
    for a in range(4):
        M=rng.integers(-3,4,(k,k))+1j*rng.integers(-3,4,(k,k)); P.append((M+M.conj().T)/2)
    H=rng.integers(-3,4,(1,2*k))+1j*rng.integers(-3,4,(1,2*k))
    Sn=[np.array(T,dtype=complex) for T in S]
    B0=sum(np.kron(P[a],Sn[a]) for a in range(4))
    D0=np.vstack((H,B0)); norm=np.linalg.norm(D0,2)
    # exact isometry in Frobenius metric, here independent numeric fixture
    sq=np.linalg.norm(D0,"fro")**2
    expected=np.linalg.norm(H,"fro")**2+2*sum(np.linalg.norm(A,"fro")**2 for A in P)
    assert abs(sq-expected)<1e-10
    for j in range(15):
        v=rng.normal(size=4);v/=np.linalg.norm(v)
        R=norm+3
        X=np.kron(np.eye(k),sum(R*v[a]*Sn[a] for a in range(4)))
        for t in (0,.1,.5,1):
            Dt=t*D0-np.vstack((np.zeros_like(H),X))
            smallest=np.linalg.svd(Dt,compute_uv=False)[-1]
            assert smallest>=R-t*norm-1e-10
    print(f"k={k}, 60 noncommuting exterior homotopy bound tests, raw chart isometry passed.")

# Exact incidence derivative in the Hermitian coefficient directions; complex
# target viewed as 4k real dimensions. Include zero-filled block fixtures.
def realify(z):
    return s.Matrix([s.re(x) for x in z]+[s.im(x) for x in z])
for k in (3,5):
    herm=[]
    for a in range(k):
        M=s.zeros(k);M[a,a]=1;herm.append(M)
        for b in range(a+1,k):
            M=s.zeros(k);M[a,b]=M[b,a]=1;herm.append(M)
            M=s.zeros(k);M[a,b]=I;M[b,a]=-I;herm.append(M)
    for v in (s.Matrix([1,I]+[0]*(2*k-2)),s.Matrix([j+1+I*(j%3) for j in range(2*k)])):
        image=s.Matrix.hstack(*[realify(s.kronecker_product(M,sig)*v) for M in herm for sig in S])
        assert image.rank()==4*k
    print(f"k={k}: exact Hermitian-coefficient normal derivative full real rank {4*k}, including sparse v.")
# Quaternion tangent is real orthogonal at every nonzero v.
a,b,c,d=s.symbols('a b c d',real=True)
v=s.Matrix([a+I*b,c+I*d])
for m in range(4):
    for n in range(4):
        assert s.simplify(s.re((v.H*S[m].H*S[n]*v)[0])-(a*a+b*b+c*c+d*d)*int(m==n))==0
print("Exact quaternion tangent Gram scalar identity passed.")
