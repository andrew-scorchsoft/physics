"""Quick kill for T17-06. With a tetrad background e_a = gamma_a (x) 1, terms with e between
the two curvatures give the internal force its own free coefficient. Also: sign of the
0- kinetic term in the published combination T_abcd T^abcd - 4 T_abcd T^acbd + T_abcd T^cdab."""
import numpy as np, itertools
s0=np.eye(2); s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
g=[np.kron(s[2],s0)]+[np.kron(1j*s[1],x) for x in s]; eta=np.diag([1.,-1,-1,-1])
g5=1j*g[0]@g[1]@g[2]@g[3]
assert all(np.allclose(g[a]@g[b]+g[b]@g[a],2*eta[a,b]*np.eye(4)) for a in range(4) for b in range(4))
def sand(X): return sum(eta[a,a]*g[a]@X@g[a] for a in range(4))
sig=lambda a,b: .5j*(g[a]@g[b]-g[b]@g[a])
print("sum e^a X e_a:  X=1 (gluon, W) ->",sand(np.eye(4))[0,0].real,"* X;  X=gamma5 ->",round((sand(g5)[0]@g5[0].conj()).real,6),
      "* X;  X=sigma_ab (spin connection) -> 0:",max(np.abs(sand(sig(a,b))).max() for a in range(4) for b in range(a)))
# 0- mode: omega_{mu ab} = eps_{mu a b c} A^c, A along a time-like k (rest frame k=(w,0,0,0))
eps=np.zeros((4,)*4)
for p in itertools.permutations(range(4)): eps[p]=round(np.linalg.det(np.eye(4)[list(p)]))
def Q(k,Aup):
    w=np.einsum('mabc,c->mab',eps,Aup); T=np.einsum('m,nab->abmn',k,w); T=T-T.transpose(0,1,3,2)  # T_{ab,mn}
    up=np.einsum('abcd,ae,bf,cg,dh->efgh',T,eta,eta,eta,eta)
    return np.array([np.sum(T*up),np.sum(T*up.transpose(0,2,1,3)),np.sum(T*up.transpose(2,3,0,1))])
k=np.array([1.,0,0,0])
for n,A in (("A along k (the 0- mode)",[1.,0,0,0]),("A across k (1+ mode)",[0,1.,0,0])):
    q=Q(k,np.array(A)); print(n,"three invariants",q,"combination (1,-4,1):",q@[1,-4,1])
