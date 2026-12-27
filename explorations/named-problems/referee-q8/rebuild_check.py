# Independent rebuild: affine maps typed in, spin lifts SOLVED for (not taken from the report), all sign choices tried.
import numpy as np, itertools
from fractions import Fraction as Fr
s0=np.eye(2);sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]]);sz=np.diag([1,-1]).astype(complex)
G=[np.kron(sx,sx),np.kron(sx,sy),np.kron(sx,sz),np.kron(sy,s0),np.kron(sz,s0)]
assert all(np.allclose(G[a]@G[b]+G[b]@G[a],2*(a==b)*np.eye(4)) for a in range(5) for b in range(5))
h=Fr(1,2); I=np.eye(2); i_,j_=1j*sz,1j*sy
gens={'a':((1,-1,-1,1,1),(h,h,0,0,0),i_),'b':((-1,1,-1,1,1),(0,h,h,0,0),j_),'T':((1,1,1,1,1),(0,0,0,1,0),I),'t':((-1,-1,-1,-1,1),(0,0,0,0,1),I)}
def lift(L):  # product of gammas on flipped axes, normalised so it lies in Spin(5)
    U=np.eye(4,dtype=complex)
    for k in range(5):
        if L[k]<0: U=U@G[k]
    for k in range(5): assert np.allclose(U@G[k]@np.linalg.inv(U),L[k]*G[k])
    return U
def mul(A,B): return (tuple(x*y for x,y in zip(A[0],B[0])),tuple(p+l*q for p,l,q in zip(A[1],A[0],B[1])),A[2]@B[2])
def consistent(g,depth=8,cap=6000):
    # same affine map must always carry the same matrix
    inv=lambda A:(A[0],tuple(-l*p for l,p in zip(A[0],A[1])),np.linalg.inv(A[2]))
    S=list(g)+[inv(x) for x in g]; seen={((1,)*5,(Fr(0),)*5):np.eye(g[0][2].shape[0],dtype=complex)}; F=[((1,)*5,(Fr(0),)*5,np.eye(g[0][2].shape[0],dtype=complex))]
    for _ in range(depth):
        N=[]
        for A in F:
            for s in S:
                C=mul(A,s); k=(C[0],C[1])
                if k in seen:
                    if not np.allclose(seen[k],C[2]): return False
                else: seen[k]=C[2]; N.append(C)
        F=N
        if len(seen)>cap: break
    return True
E=lambda M:[(gens[k][0],tuple(map(Fr,gens[k][1])),M[k]) for k in 'abTt']
print('Q8 bundle consistent:',consistent(E({k:gens[k][2] for k in gens})))
for sg in itertools.product([1,-1],repeat=4):
    U={k:e*lift(gens[k][0]) for k,e in zip('abTt',sg)}
    if not consistent(E(U)): continue
    M={k:np.kron(U[k],gens[k][2]) for k in gens}
    A=np.vstack([M[k]-np.eye(8) for k in M]); dim=8-np.linalg.matrix_rank(A,tol=1e-9)
    A1=np.vstack([U[k]-np.eye(4) for k in U]); d1=4-np.linalg.matrix_rank(A1,tol=1e-9)
    print('spin structure',sg,'| doublet zero modes',dim,'| uncharged zero modes',d1)
