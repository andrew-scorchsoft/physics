"""Independent finite-dimensional checks of B6's algebra, not an all-k proof.

Real quaternionic frames, generic skew operators commuting with the three
complex structures, and an integer positive Gram pairing. The unnormalised
complex paired basis uses Gaussian integers, all intermediates below 2**53.
"""
import itertools as it
import numpy as np

I4 = np.array([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]],dtype=np.int64)
J4 = np.array([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]],dtype=np.int64)
K4 = I4 @ J4
assert np.array_equal(I4@I4,-np.eye(4)) and np.array_equal(J4@J4,-np.eye(4))
assert np.array_equal(I4@J4,-J4@I4)
epsilon = np.array([[0,1],[-1,0]])

def parity(p):
    return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))

# Direct completeness from the six printed SU4 matrices.
eta=np.zeros((3,4,4),dtype=np.int64); eb=eta.copy()
for c,x,y in it.product(range(3),repeat=3):
    eta[c,x,y]=eb[c,x,y]=(c-x)*(x-y)*(y-c)//2
for c in range(3):
    eta[c,3,c]=1; eta[c,c,3]=-1
    eb[c,3,c]=-1; eb[c,c,3]=1
sg=np.concatenate([eta,1j*eb])
eps4=np.zeros((4,)*4,dtype=np.int64)
for p in it.permutations(range(4)): eps4[p]=parity(p)
assert np.array_equal(np.einsum('cab,cde->abde',sg,sg),-2*eps4)
print('SU4 completeness: -2 epsilon in this explicit orientation, all 256 entries exact')

# For each of the three pair partitions there are eight SU4 permutations.
pair_counts={}
for p in it.permutations(range(4)):
    pair=tuple(sorted((tuple(sorted(p[:2])),tuple(sorted(p[2:])))))
    pair_counts[pair]=pair_counts.get(pair,0)+1
assert sorted(pair_counts.values())==[8,8,8]
print('Quartic pairing multiplicities 8,8,8; (C/2)*8 = 4C each')

rng=np.random.default_rng(20261231)
for m in range(1,5):
    N=4*m;n=2*m
    I=np.kron(np.eye(m,dtype=np.int64),I4)
    J=np.kron(np.eye(m,dtype=np.int64),J4)
    K=I@J
    flat=np.eye(N,dtype=np.int64)
    vs=[]
    for q in range(m):
        x=flat[:,4*q]
        vs.extend([x-1j*(I@x),J@x-1j*(K@x)])
    V=np.array(vs).T
    E=np.column_stack([V,J@V])
    assert np.array_equal(E.conj().T@E,2*flat)
    # Real frame volume: determinant E = 4^m; normalized determinant +1.
    det=np.linalg.det(E)
    assert np.isclose(det,4**m,rtol=0,atol=1e-9)
    for trial in range(3):
        Bs=[]
        for _ in range(3):
            A=rng.integers(-2,3,size=(N,N)); A=A-A.T
            # Projection onto the quaternionic commutant, without division.
            G=A-I@A@I-J@A@J-K@A@K
            assert np.array_equal(G.T,-G)
            assert all(np.array_equal(G@Q,Q@G) for Q in (I,J,K))
            # B(x,y)=g(Q G x,y), use complex bilinear metric.
            Bs.append(np.array([E.T@(Q@G).T@E for Q in (flat,I,J,K)]))
        B=np.array(Bs)
        # Fixed positive diagonal Gram inverse pairing weights 1,2,3.
        B0=B[:,0]; weights=np.array([1,2,3])
        P=B0[:,:n,n:]
        assert np.array_equal(P,P.transpose(0,2,1))
        pair=lambda x,y:np.einsum('a,aij,akl->ijkl',weights,x,y,optimize=True)
        pp=pair(P,P); S=pp+pp.transpose(0,2,1,3)+pp.transpose(0,2,3,1)
        A=pair(B0,B0)
        II=sum(pair(B[:,s],B[:,s]) for s in (1,2,3))
        R=np.einsum('xzyw->xyzw',II)-np.einsum('yzxw->xyzw',II)+2*A-np.einsum('yzxw->xyzw',A)-np.einsum('zxyw->xyzw',A)
        # The tensors above are indexed by arguments: R_ijkl.
        # Compare all type combinations, not only one sectional component.
        R_expected=2*np.einsum('ab,cd,ijkl->aibjckdl',epsilon,epsilon,S).reshape(N,N,N,N)
        if not np.array_equal(R,R_expected):
            print("MISMATCH",m,trial,np.max(np.abs(R-R_expected)))
            raise AssertionError("Gauss-O'Neill spin identity")
    print(f'm={m}, complex horizontal dimension {n}: all spin components exact, 3 trials')
print("Checks passed; constant and physical orientation still rely on the stated analytic proof/conventions.")
