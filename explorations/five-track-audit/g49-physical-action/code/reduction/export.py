"""export real-coordinate -> fermion matrix tensors for the k=2 centred integral (tag susy/printed/flipI1), C=1; also P^c check data"""
import numpy as np,sys
from zm import *
from verifyA import coeffs
def herm(k):
    T=[]
    for i in range(k):
        for j in range(i+1,k):
            m=np.zeros((k,k),complex);m[i,j]=m[j,i]=1/np.sqrt(2);T.append(m)
            m=np.zeros((k,k),complex);m[i,j]=-1j/np.sqrt(2);m[j,i]=1j/np.sqrt(2);T.append(m)
    for l in range(1,k):
        d=np.zeros(k);d[:l]=1;d[l]=-l;T.append(np.diag(d/np.linalg.norm(d)).astype(complex))
    T.append(np.eye(k)/np.sqrt(k)); return T
def coords(k):
    T=herm(k); L=[]
    z=lambda:[np.zeros((6,k,k),complex),np.zeros((4,k,k),complex),np.zeros((2,k),complex),np.zeros((2,k),complex)]
    for a in range(6):
        for t in T: q=z();q[0][a]=t;L.append(q)
    for m in range(4):
        for t in T[:-1]: q=z();q[1][m]=t;L.append(q)
    for x in range(2):
        for i in range(k):
            for ph in (1,1j): q=z();q[2][x,i]=ph/np.sqrt(2);q[3][x,i]=np.conj(ph)/np.sqrt(2);L.append(q)
    return L
def tensors(k,tag,C=1.0):
    ix=Idx(k);c=coeffs(C,tag);L=coords(k);Th=herm(k)
    # fermion basis: remove trace of theta
    cols=[]
    n=ix.n; U=[]
    for nm in ('lam','th'):
        for x in range(2):
            for A in range(4):
                for t in (Th if nm=='lam' else Th[:-1]):
                    v=np.zeros((2,4,k,k),complex);v[x,A]=t;u=np.zeros(n,complex);u[ix.sl(nm)]=v.ravel();U.append(u)
    for I in range(ix.off['mu'][0],n): u=np.zeros(n,complex);u[I]=1;U.append(u)
    U=np.array(U).T; Ts=[]
    for q in L:
        K=structures(ix,*q);A=sum(c[s]*anti(K[s]) for s in K);Ts.append(U.T@A@U)
    return L,np.array(Ts)
if __name__=='__main__':
    k=int(sys.argv[1]);tag=sys.argv[2];L,T=tensors(k,tag)
    with open(f'T{k}_{tag}.txt','w') as f:
        nz=np.argwhere(np.abs(T)>1e-12);nz=nz[nz[:,1]<nz[:,2]];f.write(f'{k} {T.shape[0]} {T.shape[1]} {len(nz)}\n')
        for i,I,J in nz:f.write(f'{i} {I} {J} {T[i,I,J].real:.17g} {T[i,I,J].imag:.17g}\n')
        # matrices of coordinates
        for q in L:
            f.write(' '.join(f'{z.real:.17g} {z.imag:.17g}' for z in np.concatenate([q[0].ravel(),q[1].ravel(),q[2].ravel()]))+'\n')
    rng=np.random.default_rng(0);x=rng.normal(size=len(L));B=[sum(xi*q[b] for xi,q in zip(x,L)) for b in range(4)]
    A=np.einsum('i,iIJ->IJ',x,T); s,ld=np.linalg.slogdet(A); print('dims',T.shape,'test S_B',SB(1.0,*B,sx=-1),'half logdet',ld/2,'phase det',np.angle(s))
    np.savetxt(f'x{k}.txt',x)
