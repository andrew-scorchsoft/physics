"""Independent exact Wick continuation and source spin-block calculation.
No sampler or previous candidate code imports. All matrix entries exact.
"""
from sympy import Matrix, I, eye, zeros, diag, kronecker_product as K, simplify
from itertools import product
E=Matrix([[0,1],[-1,0]])
tau=[Matrix([[0,1],[1,0]]),Matrix([[0,-I],[I,0]]),diag(1,-1)]
assert E==I*tau[1]
def off(a,b):
    return zeros(a.rows,a.cols).row_join(a).col_join(b.row_join(zeros(b.rows,b.cols)))
sigma_E0=eye(2)
gE0=off(sigma_E0,sigma_E0)
gEi=[off(I*t,-I*t) for t in tau]
gL0=I*gE0
gL=[gL0]+gEi
etaL=[-1,1,1,1]
assert all(gL[i]*gL[j]+gL[j]*gL[i]==2*(i==j)*etaL[i]*eye(4) for i,j in product(range(4),repeat=2))
g5=-I*gL[0]*gL[1]*gL[2]*gL[3]
assert g5==diag(1,1,-1,-1)
# a_L^0 -> -i a_E^4, so a_L,0 -> +i a_E^4.  Multiply by gamma_L^0.
gE=gEi+[I*gL0]
assert gE[-1]==-gE0
assert all(gE[i]*gE[j]+gE[j]*gE[i]==2*(i==j)*eye(4) for i,j in product(range(4),repeat=2))
sig=[g[:2,2:] for g in gE]
def levi(i,j,k):
    if len({i,j,k})<3:return 0
    return (-1)**sum(int(bool(v>w)) for n,v in enumerate((i,j,k)) for w in (i,j,k)[n+1:])
def thooft(c,sgn):
    return Matrix(4,4,lambda a,b: sgn*int(c==b) if a==3 and b<3 else -sgn*int(c==a) if b==3 and a<3 else levi(c,a,b) if a<3 and b<3 else 0)
eta=[thooft(c,1) for c in range(3)]
bar=[thooft(c,-1) for c in range(3)]
for a,b in product(range(4),repeat=2):
    assert sig[a]*sig[b].H-sig[b]*sig[a].H==sum((2*I*eta[c][a,b]*tau[c] for c in range(3)),zeros(2))
    assert sig[a].H*sig[b]-sig[b].H*sig[a]==sum((2*I*bar[c][a,b]*tau[c] for c in range(3)),zeros(2))
Sig=eta+[I*b for b in bar];Sb=[-s.conjugate() for s in Sig]
g6=[off(s,b) for s,b in zip(Sig,Sb)]
C4=diag(-E,E);C6=off(-I*eye(4),-I*eye(4));C10=K(C4,C6)
assert C10*C10==eye(32)
Gs=[K(g,eye(8)) for g in gE]+[K(g5,g) for g in g6]
assert all(Gs[i]*Gs[j]+Gs[j]*Gs[i]==2*(i==j)*eye(32) for i,j in product(range(10),repeat=2))
# Lower-index 10D spinor coefficient, with its dual embedded using theta upper,
# lambda lower. Convert lambda_lower = -E lambda_upper afterward.
cols_theta=[8*p+A for p in (0,1) for A in range(4)]
cols_lambda=[8*p+A for p in (2,3) for A in range(4,8)]
U=zeros(32,16)
for j,k in enumerate(cols_theta+cols_lambda): U[k,j]=1
U=U*diag(eye(8),K(-E,eye(4)))
# Source (4.9) has negative overall action coefficient and Gamma_{AB}=Gamma C^{-1}.
G=[-U.T*g*C10*U for g in Gs]
assert all(g==g.T for g in G)
for a in range(6):
    assert G[a+4][:8,:8]==-I*K(E,Sig[a])
    assert G[a+4][8:,8:]==+I*K(E,Sig[a].conjugate())
for u in range(4):
    assert G[u][:8,8:]==+I*K(sig[u],eye(4))
print("Lorentzian Clifford; Wick g5 = diag(1,1,-1,-1): PASS")
print("Effective Euclidean a4 coupling -g_E^0 and both SWY (3.11)/(A.6) identities: PASS")
print("10D Euclidean Clifford and symmetric restricted source tensors: PASS")
print("Derived action tensors: theta-theta = -i E Sigma; lambda-lambda = +i E Sigma*; theta-lambda = +i sigma.")
