"""Independent induced-connection, Pontryagin and calibrated contrast checks."""
from itertools import combinations
import random
import sympy as s

J=s.diag(s.Matrix([[0,-1],[1,0]]),s.Matrix([[0,-1],[1,0]]))
pairs=list(combinations(range(4),2))

def wedge_trace(curv):
    return 2*s.trace(curv[(0,1)]*curv[(2,3)]-curv[(0,2)]*curv[(1,3)]+curv[(0,3)]*curv[(1,2)])

def geometry(shape, holomorphic=False):
    B=[s.Matrix.vstack(*(A[:,i].T for A in shape)) for i in range(4)]
    RT={(i,j):B[i].T*B[j]-B[j].T*B[i] for i,j in pairs}
    RN={(i,j):B[i]*B[j].T-B[j]*B[i].T for i,j in pairs}
    # Induced normal and tangent Pontryagin cancel pointwise in flat ambient.
    assert s.simplify(wedge_trace(RT)+wedge_trace(RN))==0
    G=sum(s.trace(A*B)**2 for A in shape for B in shape)
    H=sum(s.trace(A*B*A*B) for A in shape for B in shape)
    S=sum((A*A for A in shape),s.zeros(4))
    T=s.trace(S*S)
    assert s.simplify(2*sum(s.trace(M.T*M) for M in RT.values())-2*(G-H))==0
    assert s.simplify(2*sum(s.trace(M.T*M) for M in RN.values())-2*(T-H))==0
    C=s.expand(4*(G-T))
    if holomorphic:
        assert s.simplify(H)==0
        assert s.simplify(C-4*wedge_trace(RT))==0  # -32 pi^2 p1(T)
    E=s.expand(2*(G-H)-4*T+s.trace(S)**2)
    P=s.expand(s.trace(S)**2-2*T)
    if holomorphic: assert s.simplify(C-2*(E-P))==0
    return C,E,P

a,b=s.symbols('a b',real=True)
A=s.diag(a,-a,b,-b)
assert geometry([A,J*A],True)==(64*a*a*b*b,64*a*a*b*b,32*a*a*b*b)
A=s.diag(a,-a,0,0); B=s.diag(0,0,b,-b)
assert geometry([A,J*A,B,J*B],True)==(0,32*a*a*b*b,32*a*a*b*b)
random.seed(113)
for n in range(1,5):
    for _ in range(4):
        shape=[]
        for __ in range(n):
            M=s.Matrix(4,4,lambda i,j:random.randint(-2,2))
            M=M+M.T
            M=M+J*M*J
            assert M*J==-J*M and s.trace(M)==0
            shape.extend([M,J*M])
        geometry(shape,True)
        # No assumptions of holomorphic pairing for induced p1 identity.
        geometry([shape[0],s.diag(1,-2,-1,2)],False)

# normalized integrated rows: C, Euler, p1(T)-p1(N), rescaled so
# C/(32*pi²*chi)=1 for D, 0 for P; Pontryagin difference/chi=-2 vs 0.
design=s.Matrix([[1,1,-2],[0,1,0]])
assert design.rank()==2 and design.nullspace()==[s.Matrix([2,0,1])]
with_orientation_reversal=design.col_join(s.Matrix([[1,1,2],[0,1,0]]))
assert with_orientation_reversal.rank()==3

# Signed-signature contrast (log coefficients) has ratio 1, not 3/2.
def sigm(k): return sum(s.Rational(1,d) for d in range(1,k+1) if k%d==0)
def contrast(k):
    return (sigm(k)-(s.Rational(1,2)*sigm(k//2) if k%2==0 else 0))/3
assert contrast(1)==contrast(2)==s.Rational(1,3)
print('geometry review: flat induced p1 cancellation, holomorphic identity, two fixtures, orientation matrix, signature index all passed')
