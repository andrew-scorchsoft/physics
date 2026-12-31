"""local identity at k=2,3,4,5: fermionic fibre (chi-exchange quartic S in Sym^4E) vs Chern-Weil density from the monad curvature"""
from ref_euler import *
rng=np.random.default_rng(5)
def pfaff(A):
    n=len(A)
    if n==0: return 1
    return sum((-1)**(j-1)*A[0,j]*pfaff(np.delete(np.delete(A,[0,j],0),[0,j],1)) for j in range(1,n))
for k in (2,3,4,4):
    q=(rng.normal(size=(k,2))+1j*rng.normal(size=(k,2)))*.6;q-=q.mean(0);z=solve(q);F,T1,T2,H,L=curv(z);m=H.shape[1]
    V=[un(k,H[:,i]) for i in range(m)];c=lambda a,b:a@b-b@a
    K=np.array([[c(a[0],b[1])+c(b[0],a[1])+np.outer(a[2],b[3])+np.outer(b[2],a[3]) for b in V] for a in V]).reshape(m,m,-1)
    # gl pairing tr(M L^-1 M'): L^-1 acts on vec; tr(X Y)=X_ij Y_ji
    Li=np.linalg.inv(L);LK=np.einsum('ab,xyb->xya',Li,K).reshape(m,m,k,k);K2=K.reshape(m,m,k,k)
    Q=np.einsum('ijab,klba->ijkl',K2,LK);S=Q+Q.transpose(0,2,1,3)+Q.transpose(0,2,3,1)
    om=np.array([[np.trace(a[0]@b[1]-b[0]@a[1])+a[2]@b[3]-b[2]@a[3] for b in V] for a in V]);P=pfaff(om)
    f=mixdet(S)/P**4/np.pi**m;f=f if abs(f.imag)<1e-9*abs(f) else f
    print(k,'fibre',f,'Chern-Weil',density(q),'|Pf omega|',abs(P))
