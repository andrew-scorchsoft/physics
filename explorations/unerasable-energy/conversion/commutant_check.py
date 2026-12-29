"""Checks Theorems 1, 3, 4 and the twirl bound on small random examples.
Method A: dimension of the commutant from a null space (SVD).
Method B: representation-theory count, or direct perturbation theory."""
import numpy as np
rng=np.random.default_rng(5)
def herm(n): 
    x=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); return (x+x.conj().T)/2
def haar(n):
    q,r=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))); return q*(np.diag(r)/abs(np.diag(r)))
def blk(bs):
    n=sum(len(b) for b in bs); m=np.zeros((n,n),complex); i=0
    for b in bs: m[i:i+len(b),i:i+len(b)]=b; i+=len(b)
    return m
def comm_dim(Us):
    n=len(Us[0]); I=np.eye(n)
    M=np.vstack([np.kron(U,I)-np.kron(I,U.T) for U in Us])
    s=np.linalg.svd(M,compute_uv=False); return int((s<1e-9).sum())
print("== Theorem 1: commutant dimension, null space against sum of squared multiplicities")
for shells in [(2,2),(1,2,3),(3,3,1),(1,1,1)]:
    full=[blk([haar(d) for d in shells]) for _ in range(4)]
    print(" shells",shells,"full set:",comm_dim(full),"expected",len(shells))
a=[haar(2) for _ in range(4)]
print(" locked (same U on two equal shells):",comm_dim([blk([u,u]) for u in a]),"expected 4 (off-diagonal intertwiners)")
print(" missing one kind (block 1+1 in second shell):",comm_dim([blk([haar(2),haar(1),haar(1)]) for _ in range(4)]),"expected 3 > 2 shells")
print("== Two kinds of response with an environment: null space of [U x 1, X]=0")
dE=2; Us=[np.kron(blk([haar(1),haar(2)]),np.eye(dE)) for _ in range(4)]
print(" dim",comm_dim(Us),"expected shells*dE^2 =",2*dE**2)

print("== Robust bound: ||X-T(X)|| <= sup||[U,X]||; state spread <= sup, sharp")
worst=0
for t in range(20):
    shells=(2,3); dE=2; H=herm(5*dE)*.1; 
    P=[np.kron(blk([np.eye(2),0*np.eye(3)]),np.eye(dE)),np.kron(blk([0*np.eye(2),np.eye(3)]),np.eye(dE))]
    T=np.zeros_like(H); i=0
    for d in shells:
        b=H.reshape(5,dE,5,dE)[i:i+d,:,i:i+d,:]; B=np.einsum('kakb->ab',b)/d
        pr=np.zeros((5,5)); pr[i:i+d,i:i+d]=np.eye(d); T+=np.kron(pr,B); i+=d
    sup=max(np.linalg.norm(U@H-H@U,2) for U in (np.kron(blk([haar(2),haar(3)]),np.eye(dE)) for _ in range(300)))
    worst=max(worst,np.linalg.norm(H-T,2)/sup)
print(" largest ratio distance/sampled sup:",round(worst,3),"(must be <=1)")
X=np.diag([.5,-.5]); print(" sharp case spread",X[0,0]-X[1,1],"sup",round(max(np.linalg.norm(U@X-X@U,2) for U in (haar(2) for _ in range(20000))),4))

print("== Theorem 4: no first-order splitting <=> A = f(H)+i[H,D]")
E=np.array([0,0,1,1,1,2.3]); H=np.diag(E).astype(complex)
def split(A,b): 
    w=np.linalg.eigvalsh(H+b*A); return max(np.ptp(w[:2]),np.ptp(w[2:5]))/b
D=herm(6); A=np.diag(np.array([.3,.3,-1,-1,-1,2]))+1j*(H@D-D@H)
G=herm(6)
for b in (1e-2,1e-3,1e-4): print("  b=%g splitting/b: allowed form %.2e, generic %.3f"%(b,split(A,b),split(G,b)))
g=max(np.ptp(np.linalg.eigvalsh(G[:2,:2])),np.ptp(np.linalg.eigvalsh(G[2:5,2:5]))); print("  degenerate perturbation theory for generic:",round(g,3))
# reconstruct D from a random A obeying P A P = c P
A2=herm(6); 
for s,c in ((slice(0,2),.4),(slice(2,5),-.2)): A2[s,s]=c*np.eye(len(E[s]))
f=np.diag(np.diag(A2)); d=E[:,None]-E[None,:]; D2=np.where(abs(d)>0,(A2-f)/(1j*np.where(d==0,1,d)),0)
print("  reconstruction error",np.linalg.norm(f+1j*(H@D2-D2@H)-A2), "D hermitian",np.linalg.norm(D2-D2.conj().T))
