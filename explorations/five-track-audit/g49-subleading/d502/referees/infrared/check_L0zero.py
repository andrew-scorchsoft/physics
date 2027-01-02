"""L0=0 algebra at p=0: NS C,A,B|A*,B*,C* and Ramond zero modes beta0,gamma0,b0,c0 in pictures -1/2,-3/2."""
import numpy as np
# NS: Q B=-B*.  b0/L0 undefined; algebraic h(B*)=-B
Q=np.zeros((6,6)); C,A,B,As,Bs,Cs=range(6); Q[Bs,B]=-1; h=np.zeros((6,6)); h[B,Bs]=-1
P=np.eye(6)-Q@h-h@Q; assert np.allclose(P,np.diag([1,1,0,1,0,1])); print('NS: P0 = C,A,A*,C*; (xi^1,B*) is a contractible pair with local h')
# R -1/2: basis c0^e gamma^n ; Q=-b0 gamma0^2
N=14
ix=lambda e,n: 2*n+e
def ramond_half():
    Q=np.zeros((2*N,2*N)); h=Q.copy()
    for n in range(N-2): Q[ix(0,n+2),ix(1,n)]=-1; h[ix(1,n),ix(0,n+2)]=-1
    return Q,h
Q1,h1=ramond_half(); P1=np.eye(2*N)-Q1@h1-h1@Q1
keep=[i for i in range(2*N) if P1[i,i]>.5]; cut=[ix(1,N-2),ix(1,N-1)]
assert keep==[ix(0,0),ix(0,1)]+cut; print('R(-1/2): P0 = {1, gamma0} (last two are truncation edge, ghost number',N-1,'and up)')
# R -3/2: basis c0^e beta^n, gamma0 beta^n|> = n beta^(n-1)|> (sign conv.)
Q3=np.zeros((2*N,2*N)); h3=Q3.copy()
for n in range(2,N): Q3[ix(0,n-2),ix(1,n)]=-n*(n-1); h3[ix(1,n),ix(0,n-2)]=-1/(n*(n-1))
P3=np.eye(2*N)-Q3@h3-h3@Q3; keep3=[i for i in range(2*N) if P3[i,i]>.5]
assert keep3[:2]==[ix(1,0),ix(1,1)]; print('R(-3/2): P0 = {c0, c0 beta0}')
# X0 at G0=0: b0 delta'(beta0): c0 beta^n -> -> n=0: gamma0 ; n=1: -1 ; n>=2: 0
X=np.zeros((2*N,2*N)); X[ix(0,1),ix(1,0)]=1; X[ix(0,0),ix(1,1)]=-1
assert np.allclose(h1@X,0) and np.allclose(X@h3,0) and np.allclose(Q1@X,X@Q3)
assert np.linalg.matrix_rank(X[np.ix_([ix(0,0),ix(0,1)],[ix(1,0),ix(1,1)])])==2
print('X0: iso on cohomology, X0 h = h X0 = 0, [Q,X0]=0: no Ramond L0=0 propagation. PASS')
