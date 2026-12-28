"""Own code. Boson star eqs of arXiv:2209.07978 in proper distance rho, local variables.
Y=(r,w=sqrt N,psi,p=dpsi/drho,b=(omega-eV)/h,E=(d(omega-eV)/drho)/h,k=dln h/drho), h=sqrt(N) sigma.
Hermite-Simpson (Lobatto IIIA) finite differences + Newton + pseudo-arclength."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
LAM=-1/6; AL=0.1
def rhs(Y,e,al=AL,lam=LAM,pot=1.0):
    r,w,s,p,b,E,k=Y
    u=s*s
    if False: U=-np.expm1(-u) if not np.iscomplexobj(u) else 1-np.exp(-u); Up=np.exp(-u)
    else: U=(1-np.exp(-pot*u))/pot if pot else u; Up=np.exp(-pot*u)
    rho=p*p+b*b*u+U+E*E/(2*e*e)
    pt=-p*p+b*b*u-U+E*E/(2*e*e)
    pr=p*p+b*b*u-U-E*E/(2*e*e)
    z=(np.abs(r)<1e-9)
    rr=np.where(z,1.0,r)
    dw=np.where(z,0,(1-w*w)/(2*rr)-lam*r/2-al*r*rho)
    c=lam/2+al*rho
    dk=np.where(z,(2*al*pr-lam+2*c/3)/2,-k*k-dw/rr-w*k/rr-lam+2*al*pt)
    dp=np.where(z,(Up-b*b)*s/3,-(2*w/rr+k)*p+(Up-b*b)*s)
    db=E-k*b
    dE=np.where(z,2*e*e*u*b/3,-2*w/rr*E+2*e*e*u*b)
    return np.array([w,dw,p,dp,db,dE,dk])
def jac(Y,*a,**kw):
    n=Y.shape[1];J=np.empty((7,7,n));d=1e-30
    for j in range(7):
        Z=Y.astype(complex);
        if j==0:
            Z[0]=np.where(np.abs(Y[0])<1e-9,0,Z[0]+1j*d)
        else: Z[j]=Z[j]+1j*d
        J[:,j]=rhs(Z,*a,**kw).imag/d
    return J
class BVP:
    """unknown X=[Y (7*(n+1)), L, e]; rho=L*g(s). bc right via function"""
    def __init__(S,mesh,right,npar_free=('L',),**kw):
        S.s=mesh;S.n=len(mesh)-1;S.right=right;S.kw=kw
    def split(S,X): return X[:-2].reshape(S.n+1,7).T,X[-2],X[-1]
    def res(S,X,J=False):
        Y,L,e=S.split(X);n=S.n;ds=np.diff(S.s);h=L*ds
        f=rhs(Y,e,**S.kw)
        Ym=.5*(Y[:,1:]+Y[:,:-1])-h/8*(f[:,1:]-f[:,:-1])
        fm=rhs(Ym,e,**S.kw)
        R=Y[:,1:]-Y[:,:-1]-h/6*(f[:,1:]+f[:,:-1]+4*fm)
        lb=np.array([Y[0,0],Y[1,0]-1,Y[3,0],Y[5,0],Y[6,0]])
        rb=S.right(Y[:,-1],e)
        F=np.concatenate([lb,R.T.ravel(),rb])
        if not J: return F
        A=jac(Y,e,**S.kw);Am=jac(Ym,e,**S.kw);I=np.eye(7)[:,:,None]
        dml=.5*I+h/8*A[:,:,:-1]; dmr=.5*I-h/8*A[:,:,1:]
        Bl=-I-h/6*(A[:,:,:-1]+4*np.einsum('ijn,jkn->ikn',Am,dml))
        Br= I-h/6*(A[:,:,1:]+4*np.einsum('ijn,jkn->ikn',Am,dmr))
        # d/dL
        fL=-ds/8*(f[:,1:]-f[:,:-1])
        RL=-ds/6*(f[:,1:]+f[:,:-1]+4*fm)-h/6*4*np.einsum('ijn,jn->in',Am,fL)
        de=1e-30j;fe=rhs(Y.astype(complex),e+de,**S.kw).imag/1e-30
        fme=rhs(Ym.astype(complex),e+de,**S.kw).imag/1e-30+np.einsum('ijn,jn->in',Am,-h/8*(fe[:,1:]-fe[:,:-1]))
        Re=-h/6*(fe[:,1:]+fe[:,:-1]+4*fme)
        rows=[];cols=[];v=[]
        rows+=[0,1,2,3,4];cols+=[0,1,3,5,6];v+=[1.]*5
        i,j=np.meshgrid(range(7),range(7),indexing='ij');N=np.arange(n)
        ri=(5+7*N[None,None]+i[:,:,None]).ravel()
        nr=len(rb);nx=len(X);m=5+7*n
        yb=Y[:,-1].astype(complex);RB=np.zeros((nr,8))
        for q in range(7):
            z=yb.copy();z[q]+=1e-30j;RB[:,q]=np.imag(S.right(z,e))/1e-30
        RB[:,7]=np.imag(S.right(yb,e+1e-30j))/1e-30
        ii,jj=np.meshgrid(range(nr),list(range(7)),indexing='ij')
        rows=np.concatenate([rows,ri,ri,(5+np.arange(7*n)),(5+np.arange(7*n)),(m+ii).ravel(),m+np.arange(nr)])
        cols=np.concatenate([cols,(7*N[None,None]+j[:,:,None]).ravel(),(7*N[None,None]+7+j[:,:,None]).ravel(),np.full(7*n,nx-2),np.full(7*n,nx-1),(7*n+jj).ravel(),np.full(nr,nx-1)])
        v=np.concatenate([v,Bl.ravel(),Br.ravel(),RL.T.ravel(),Re.T.ravel(),RB[:,:7].ravel(),RB[:,7]])
        return F,sp.csr_matrix((v,(rows,cols)),shape=(m+nr,nx))
    def solve(S,X,extra,tol=2e-9,maxit=12,verb=False,damp=2.0):
        """extra(X)->(values list, rows (sparse or dense) ) closing eqs"""
        for it in range(maxit):
            F,J=S.res(X,True);g,G=extra(X)
            A=sp.vstack([J,sp.csr_matrix(np.atleast_2d(G))]).tocsc();rh=-np.concatenate([F,np.atleast_1d(g)])
            dX=sl.splu(A,permc_spec="NATURAL").solve(rh)
            mx=np.abs(dX).max();
            if not np.isfinite(mx): return None
            lam=min(1,damp/mx);X=X+lam*dX
            if verb: print(it,mx,np.abs(rh).max())
            if mx<tol: S.J=A;return X
        return None
def globals_(Y,e,al=AL,lam=LAM):
    r,w,s,p,b,E,k=Y[:,-1]
    Om=b*w+r*E;QN=r*r*E/e**2;Qe=r*r*E/e
    M=r*(1-w*w)/2-lam*r**3/6+al*Qe**2/(2*r)
    return Om,QN,M
