"""Method D (finite-dimensional quantum). Local projector constraints on spins with integer clocks.
Bond heights T_x in {0..tmax}, |T_x-T_{x+1}|=1 (even bonds even heights). Constraint at x: when both neighbours sit at T_x+1,
P_x = (1/2)(|T_x> - |T_x+2>G_x)(h.c.).  Count common zero states and test whether they carry signals."""
import numpy as np, itertools, scipy.sparse as sp
def build(n,tmax,seed=0,swap=True):
    nb=n-1; surf=[T for T in itertools.product(range(tmax+1),repeat=nb) if all(T[x]%2==x%2 for x in range(nb)) and all(abs(T[x]-T[x+1])==1 for x in range(nb-1))]
    ix={T:i for i,T in enumerate(surf)}; d=2**n; rng=np.random.default_rng(seed)
    def G(x):
        if swap: g=np.eye(4)[[0,2,1,3]]
        else: g=np.linalg.qr(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))[0]
        return sp.kron(sp.kron(sp.identity(2**x),g),sp.identity(2**(n-x-2))).tocsr()
    Gs=[G(x) for x in range(nb)]; I=sp.identity(d); N=len(surf); C=[]
    for x in range(nb):
        M=sp.lil_matrix((N,N)); blocks=sp.csr_matrix((N*d,N*d),dtype=complex)
        for T in surf:
            up=T[:x]+(T[x]+2,)+T[x+1:]
            if up in ix:
                i,j=ix[T],ix[up]; E=lambda a,b:sp.csr_matrix(([1.],([a],[b])),shape=(N,N))
                blocks=blocks+.5*(sp.kron(E(i,i),I)+sp.kron(E(j,j),I)-sp.kron(E(j,i),Gs[x])-sp.kron(E(i,j),Gs[x].conj().T))
        C.append(blocks.tocsr())
    return surf,ix,Gs,C
if __name__=="__main__":
    for n,tmax,sw in((4,5,True),(4,5,False),(5,4,False)):
        surf,ix,Gs,C=build(n,tmax,swap=sw); A=sum(C).toarray(); w,v=np.linalg.eigh(A); k=int((w<1e-9).sum()); d=2**n
        cm=max(abs(C[x]@C[x+1]-C[x+1]@C[x]).max() for x in range(len(C)-1))
        print(f"n={n} tmax={tmax} swap={sw}: {len(surf)} clock surfaces, common zero states {k} (2^n={d}), gap {w[k]:.3f}, max [P_x,P_x+1] {cm:.2f}")
        ker=v[:,:k].reshape(len(surf),d,k); i0=min(range(len(surf)),key=lambda i:sum(surf[i])); i1=max(range(len(surf)),key=lambda i:sum(surf[i]))
        U=ker[i1]@np.linalg.inv(ker[i0]); print("   first surface",surf[i0],"last",surf[i1]," transport unitary? %.1e"%abs(U.conj().T@U-np.eye(d)).max())
        X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1]);op=lambda y,M=X:np.kron(np.kron(np.eye(2**y),M),np.eye(2**(n-y-1)))
        a=U@op(0)@U.conj().T; print("   |[X_0 at first surface, Z_y at last]| y=0..:",[round(float(np.linalg.norm(a@op(y,Z)-op(y,Z)@a,2)),3) for y in range(n)])
