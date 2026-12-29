"""Interacting check: mixed-field Ising, 10 spins, one site per block, full operator evolution.
Tail = distance of advance from its best truncation to sites <= x+n (partial trace)."""
import numpy as np
L=10; X=np.array([[0,1],[1,0.]]);Z=np.diag([1.,-1]);I=np.eye(2)
def op(d):
    M=np.eye(1)
    for i in range(L): M=np.kron(M,d.get(i,I))
    return M
terms=[(i,i+1,op({i:Z,i+1:Z})) for i in range(L-1)]+[(i,i,1.05*op({i:X})+.5*op({i:Z})) for i in range(L)]
def H(j): return sum((t for a,b,t in terms if a>=j),np.zeros((2**L,2**L)))
eig=[np.linalg.eigh(H(j)) for j in range(L)]
def ev(j,s,A):
    w,V=eig[j]; B=V.T@A@V; p=np.exp(-1j*w*s); return V@(p[:,None]*B*p.conj())@V.T
def tail(A,n):
    r=2**(L-n); B=A.reshape(2**n,r,2**n,r); R=np.einsum('aibi->ab',B)/r
    return np.linalg.norm(A-np.kron(R,np.eye(r)),2)
for d in (.05,.1,.2,.3,.5,.8):
  for nm,sg in (("+",1),("-",-1)):
    x=1; k=(H(x)-H(x+1)).astype(complex)
    for j in range(x+1,L): k=ev(j,sg*d,k)
    print("delta",nm,d,"norm %.2f"%np.linalg.norm(k,2),"tails beyond x+1,..:",["%.0e"%tail(k,n) for n in range(x+2,L)],flush=True)
