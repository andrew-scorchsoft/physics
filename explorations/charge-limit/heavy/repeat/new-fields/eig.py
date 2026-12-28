from ad import *
import scipy.sparse.linalg as spl
def eigs(P,u,a,q2,k=6,sig=0.,ref=None):
    """J v = lam W v, W=-1 on Einstein rows, +1 on Maxwell and scalar rows (so every field has a Laplacian-like positive principal part), 0 on boundary rows; eigenvalues nearest zero"""
    P.setref(u); P.ref=P.ref if ref is None else ref; rows,r,Ra,Rq=P.system(u,a,q2); fac=P.factor(rows); W=np.zeros((P.ns,P.nw,7)); W[1:-1,1:,:5]=-1; W[1:-1,1:,5:]=1; W=W.reshape(-1)
    op=spl.LinearOperator((len(W),)*2,matvec=lambda x:P.solve(fac,(W*x).reshape(-1,1))[:,0],dtype=float); e,V=spl.eigs(op,k=k,which='LM',tol=1e-6); return 1/e,V
if __name__=='__main__':
    for f in sys.argv[1:]:
        P,u,a,q2=start(f); z=np.load(f); l,V=eigs(P,u,a,q2,ref=np.ascontiguousarray(z['ref'])); o=np.argsort(-l.real); K=P.diag(u,q2)['K'].max(); 
        T=z['T0']; j=np.abs(l).argmin(); v=V[:,j].real; om=P.om(); ov=abs((om**2*v)@T)/np.sqrt((om**2*v@v)*(om**2*T@T))
        print(f,'a=%.5f K=%.0f'%(a,K),'eig nearest 0:',np.round(l[o],4),'overlap of smallest with branch tangent %.3f'%ov,flush=True)
