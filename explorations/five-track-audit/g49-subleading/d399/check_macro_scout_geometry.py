"""Exact rational checks accompanying MACRO-SCOUT.md (not a string amplitude)."""
from itertools import product
import random
import sympy as s

N=4
J=s.diag(s.Matrix([[0,-1],[1,0]]),s.Matrix([[0,-1],[1,0]]))
def shape(H):
    A=s.BlockMatrix([[s.Matrix([[s.re(H[i,j]),s.im(H[i,j])],
             [s.im(H[i,j]),-s.re(H[i,j])]]) for j in range(2)] for i in range(2)]).as_explicit()
    assert A==A.T and A*J==-J*A
    return [A,J*A]
def contractions(M):
    assert all(A==A.T and s.trace(A)==0 for A in M)
    S=sum((A*A for A in M),s.zeros(4))
    T=s.trace(S*S)
    G=sum(s.trace(A*B)**2 for A in M for B in M)
    H=sum(s.trace(A*B*A*B) for A in M for B in M)
    R={(i,j,k,l):sum(A[i,k]*A[j,l]-A[i,l]*A[j,k] for A in M)
       for i,j,k,l in product(range(4),repeat=4)}
    Ric=s.Matrix(4,4,lambda i,j:sum(R[i,k,j,k] for k in range(4)))
    scal=s.trace(Ric)
    ric2=s.trace(Ric*Ric)
    riem2=sum(r*r for r in R.values())
    RN2=sum(s.trace((A*B-B*A).T*(A*B-B*A)) for A in M for B in M)
    assert Ric==-S and ric2==T
    assert s.expand(riem2-2*(G-H))==0
    assert s.expand(RN2-2*(T-H))==0
    E=riem2-4*ric2+scal**2
    P=scal**2-2*ric2
    C=4*(G-T)
    assert s.expand(riem2-2*ric2-RN2+2*G-C)==0 # BBG
    return tuple(s.factor(x) for x in (C,E,P,H))

a,b=s.symbols('a b', real=True)
C,E,P,H=contractions(shape(s.diag(a,b)))
assert (C,E,P,H)==(64*a*a*b*b,64*a*a*b*b,32*a*a*b*b,0)
print('holomorphic hypersurface C,E,P,H:',C,E,P,H)
C,E,P,H=contractions(shape(s.diag(a,0))+shape(s.diag(0,b)))
assert (C,E,P,H)==(0,32*a*a*b*b,32*a*a*b*b,0)
print('product of curves C,E,P,H:',C,E,P,H)
rng=random.Random(399)
for codim in (1,2,3):
    for _ in range(4):
        M=[]
        for __ in range(codim):
            H=s.Matrix(2,2,lambda i,j:rng.randint(-3,3)+s.I*rng.randint(-3,3))
            M+=shape((H+H.T)/2)
        C,E,P,H=contractions(M)
        assert H==0 and C==2*(E-P)
print('12 rational holomorphic shape fixtures: C = 2(E-P)')
# Special Lagrangian example: cubic from harmonic polynomial, T is completely symmetric and tracefree.
x=s.symbols('x0:4')
phi=x[0]**3-3*x[0]*x[1]**2+2*x[1]*x[2]*x[3]
assert sum(s.diff(phi,t,2) for t in x)==0
M=[s.Matrix(4,4,lambda i,j:s.diff(phi,x[k],x[i],x[j])) for k in range(4)]
assert contractions(M)[0]==0
print('special Lagrangian cubic shape fixture: C=0')

# Signed signature generating function, normalized contrast for divisor and product.
# Expand log of Euler and signed signature products without floating point.
def divisor_sum(k):
    return sum(s.Rational(1,d) for d in range(1,k+1) if k%d==0)
q=s.Symbol('q')
K=8
def series(chi,sig):
    E=-chi*sum(s.log(1-q**n).series(q,0,K+1).removeO() for n in range(1,K+1))
    S=sig*sum(s.log(1-q**n).series(q,0,K+1).removeO() for n in range(1,K+1))
    S-=s.Rational(sig+chi,2)*sum(s.log(1-q**(2*n)).series(q,0,K+1).removeO() for n in range(1,K//2+1))
    return s.expand(E),s.expand(S)
# χ/signature data of a divisor in an abelian threefold, χ=48, σ=-16;
# arbitrary nonzero χ for product of curves (e.g. χ=64), σ=0.
E1,S1=series(48,-16)
E2,S2=series(64,0)
assert s.expand(E1/48-E2/64)==0
contrast=s.expand(S1/48-S2/64)
for k in range(1,K+1):
    assert contrast.coeff(q,k)==(divisor_sum(k)-(divisor_sum(k//2)/2 if k%2==0 else 0))/3
assert contrast.coeff(q,2)/contrast.coeff(q,1)==1
print('Euler contrast 0; signed signature contrast',contrast)
