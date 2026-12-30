"""Exact Gaussian-integer Lorentzian-to-Euclidean Clifford check.
All values (including products) are small Gaussian integers, exactly
represented as complex128. No approximate comparison. No repo dependency.
Convention: eta=(-,+,...,+), a^0 -> -i a^4; pair with lower X_M.
"""
import numpy as np
from itertools import product
I=lambda n: np.eye(n,dtype=complex)
P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
E=1j*P[1]; Z=np.zeros((2,2))
def gam(s): return np.block([[Z,s],[s.conj().T,Z]])
g0e=gam(I(2))
gsp=[gam(1j*p) for p in P]
g4l=[1j*g0e,*gsp]
g4e=[*gsp,-g0e]
ch=-1j*g4l[0]@g4l[1]@g4l[2]@g4l[3]
assert np.array_equal(ch,np.diag([1,1,-1,-1]))
assert np.array_equal(ch,g4e[0]@g4e[1]@g4e[2]@g4e[3])
eta=np.zeros((3,4,4),complex); bar=eta.copy()
for t in range(3):
    j=(t+1)%3; k=(t+2)%3
    eta[t,j,k]=bar[t,j,k]=1
    eta[t,3,t]=1; bar[t,3,t]=-1
eta-=eta.transpose(0,2,1).copy();bar-=bar.transpose(0,2,1).copy()
S=np.concatenate([eta,1j*bar]); Sb=-S.conj()
g6=[np.block([[np.zeros((4,4)),u],[v,np.zeros((4,4))]]) for u,v in zip(S,Sb)]
C4=np.block([[-E,Z],[Z,E]])
C6=-1j*np.block([[np.zeros((4,4)), I(4)],[I(4),np.zeros((4,4))]])
C=np.kron(C4,C6)
GL=[np.kron(g,I(8)) for g in g4l]+[np.kron(ch,g) for g in g6]
GE=[np.kron(g,I(8)) for g in g4e]+[np.kron(ch,g) for g in g6]
metric=[-1]+[1]*9
for t,u in product(range(10),repeat=2):
    assert np.array_equal(GL[t]@GL[u]+GL[u]@GL[t],2*metric[t]*(t==u)*I(32))
    assert np.array_equal(GE[t]@GE[u]+GE[u]@GE[t],2*(t==u)*I(32))
assert np.array_equal(C@C,I(32))
for g in GL+GE:
    assert np.array_equal(C@g@C,-g.T)
assert np.array_equal(GE[3],1j*GL[0])
for t in range(3): assert np.array_equal(GE[t],GL[t+1])
B=-C@GL[0]
assert np.array_equal(B.conj()@B,I(32))
for g in GL: assert np.array_equal(B@g,g.conj()@B)
# Lorentzian Majorana adjoint: psi*=B psi, psi^dagger Gamma^0 = psi^T C.
assert np.array_equal(B.T@GL[0],C)
# chirality product real, involution, preserved by conjugation.
ch6=1j*g6[0]@g6[1]@g6[2]@g6[3]@g6[4]@g6[5]
print('6D chirality diagonal',np.diag(ch6))
ch10=np.kron(ch,ch6)
assert np.array_equal(ch10@ch10,I(32))
assert np.array_equal(B@ch10,ch10.conj()@B)
for g in GL+GE: assert np.array_equal(ch10@g+g@ch10,np.zeros((32,32)))
# no Euclidean Majorana-Weyl: B_E=C*Gamma? complex chirality swaps under conjugation
# Lorentzian B still maps spatial gamma to conjugate, but sends Gamma_E^4 to minus conjugate.
assert np.array_equal(B@GE[3],-GE[3].conj()@B)
# Verify Eq.3.11 with effective sigma (i sigma, -I) from Wick, not literal A.2 first slot.
sig=[g[:2,2:] for g in g4e]
for t,u in product(range(4),repeat=2):
    assert np.array_equal(sig[t]@sig[u].conj().T-sig[u]@sig[t].conj().T,
        2j*sum(eta[c,t,u]*P[c] for c in range(3)))
    assert np.array_equal(sig[t].conj().T@sig[u]-sig[u].conj().T@sig[t],
        2j*sum(bar[c,t,u]*P[c] for c in range(3)))
# Bilinear chiral representation on upper theta / upper lambda.
emb=np.zeros((32,16),complex)
emb[[4,5,6,7,12,13,14,15],:8]=np.kron(-E,I(4))
emb[[16,17,18,19,24,25,26,27],8:]=I(8)
# Adj coefficients include the minus sign in (4.9).
K=np.array([-emb.T@C@g@emb for g in GE])
assert np.array_equal(K,K.transpose(0,2,1))
for t in range(4):
    assert np.array_equal(K[t,:8,8:],1j*np.kron(sig[t],I(4)))
for a in range(6):
    assert np.array_equal(K[4+a,:8,:8],-1j*np.kron(E,S[a]))
    assert np.array_equal(K[4+a,8:,8:],1j*np.kron(E,S[a].conj()))
for t,u in product(range(10),repeat=2):
    assert np.array_equal(K[t]@K[u].conj().T+K[u]@K[t].conj().T,2*(t==u)*I(16))
print('10D Lorentzian Clifford and MW reality, Euclidean Clifford, charge conjugation, Wick, chirality and all 100 chiral block identities verified')
print('A.1 continued: diag(+,+,-,-); Wick sigma4=-I; Eq.3.11 exactly verified')
print('SWY (4.9) adjoint coefficients: (-i E Sigma, +i E Sigma*, +i sigma)')
# Compare the certified linear transformations with the chiral
# 10D spinor bilinear, after (4.12) plus the real field map.
# These entries are copied from B's certificate: 4L, reduced to one colour.
AA=[[(0,-2j),(0,-2),(4,2j),(4,-2)],[(4,2j),(4,-2),(0,2j),(0,2)]]
HH=[[(2,-1),(1,-1),(3,-1),(3,1j),(1,1j),(2,1j)],
    [(6,-1),(5,-1),(7,-1),(7,1j),(5,1j),(6,1j)]]
U_a=np.diag([1,1,1,-1])
U_h=np.zeros((6,6))
for i,k in enumerate([-2,3,-1,4,6,-5]): U_h[i,abs(k)-1]=np.sign(k)
for q in range(2):
    L_a=np.zeros((4,8),complex);L_h=np.zeros((6,8),complex)
    for i,(s,c) in enumerate(AA[q]): L_a[i,s]=c
    for i,(s,c) in enumerate(HH[q]): L_h[i,s]=c
    La=-U_a.T@L_a # source theta has minus sign from common rephase
    Lh=U_h.T@L_h
    candidates=[]
    for e in range(8):
        for f in [1,-1,1j,-1j]:
            if np.array_equal(La,2*f*K[:4,8+e,:8]) and np.array_equal(Lh,f*K[4:,8+e,8:]):
                candidates.append((e,f))
    print('Q basis',q,'physical projected spinor/coupling:',candidates)
    assert candidates==([(4,-1j)] if q==0 else [(0,1j)])
    # Per flavour and colour, independent fundamental rows (mu,mubar)
    # 4L on real and imaginary sampler w coordinates.
    Re=np.array([[0,2],[2,0]]) if q==0 else np.array([[-2,0],[0,2]])
    Im=np.array([[0,-2j],[2j,0]]) if q==0 else np.array([[-2j,0],[0,-2j]])
    # V=E w_src*, fermion rephase common and factored out.
    L_w=-E@(Re-1j*Im); L_bar=-E@(Re+1j*Im)
    e,f=candidates[0]; beta=f*I(2)[:,e//4]
    L_up=E@L_w
    assert np.array_equal(L_up,4j*np.outer(beta,[1,0]))
    assert np.array_equal(L_bar,4j*np.outer(beta,[0,1]))
    print('Q basis',q,'delta w^up = 4i beta mu, delta barw^up = 4i beta mubar verified')
