"""Same fits with supernovae, compressed losslessly enough onto 70 log-distance nodes. python nec_sn.py DATA_DIR"""
import numpy as np, nec_fit as N
def comp(sn):
    z,zh,mu,S=sn; k=5/np.log(10); nod=np.unique(np.r_[np.linspace(z.min()**.5,z.max()**.5,70)**2]); nod[0]=z.min(); nod[-1]=z.max()
    B=np.array([np.interp(z,nod,e) for e in np.eye(len(nod))]).T        # ln(D/z) interpolated on nodes
    y=S@(mu-k*np.log(z*(1+zh))); A=k*(S@B); use=np.linalg.norm(A,axis=0)>0
    Q,R=np.linalg.qr(A); off=float(((y-Q@(Q.T@y))**2).sum())
    # residual = R*ln(D/z)[nodes] - Q'y ; express in (z,zh,mu,S) form: k*log(d*(1+zh))-mu with zh=0
    return (nod,np.zeros(len(nod)),k*np.log(nod),R/k,off,Q.T@y)
from scipy.optimize import nnls
def nec(resid,start=None,it=60):
    """Gauss-Newton with an exact non-negative least-squares step (density = offset + non-negative upward steps in z)."""
    nb=N.nb; T=np.zeros((nb+2,nb+3)); T[:nb,1:nb]=np.tril(np.ones((nb,nb)))[:,1:]; T[:nb,0]=1; T[:nb,nb+2]=-1; T[nb,nb]=T[nb+1,nb+1]=1
    p=start.copy() if start is not None else np.r_[np.full(nb,.32),.0224,.1398]; best=np.inf
    p[:nb]=np.maximum.accumulate(p[:nb])   # start must be feasible, or damped steps keep the violation
    for i in range(it):
        r,J=resid(p[:nb],p[nb],p[nb+1],None); ch=r@r
        A=J@T; q,_=nnls(A,J@p-r,maxiter=20000); new=T@q; t=1.
        while t>1e-6:
            try: rr,_=resid(*(lambda x:(x[:nb],x[nb],x[nb+1]))(p+t*(new-p)),None); ok=rr@rr<ch-1e-9
            except ValueError: ok=False
            if ok: break
            t/=2
        if not ok or ch-rr@rr<1e-6: 
            if ok: p=p+t*(new-p); r=rr
            break
        p=p+t*(new-p); r=rr
    return (.5*float(r@r),p,r)
import sys
def run(name):
    c=comp(N.load_sn(name)); nod,zh,mu0,Rk,off,q=c
    # shift so that S@(mu)=q : solve with extra constant row
    old=N.resid
    def resid(f,b,m,sn,**kw):
        r,J=old(f,b,m,None); d,Jd,md=N.DM(nod,f,m); k=5/np.log(10); JJ=np.zeros((len(nod),N.nb+2)); JJ[:,:N.nb]=k*Jd/d[:,None]; JJ[:,N.nb+1]=k*md/d
        return np.r_[r,Rk@(k*np.log(d/nod))-q],np.vstack([J,Rk@JJ])
    N.resid=resid; ref=None
    fake=(None,None,None,np.zeros((len(nod),1)))
    for kind in('LCDM','w0wa','NEC'):
        b=N.fit(kind,fake) if kind!='NEC' else min((nec(resid,s0) for s0 in [None,last[1],np.r_[np.linspace(.25,.6,N.nb),.0224,.14]]),key=lambda x:x[0]); last=b; ch=2*b[0]+off; ref=ch if ref is None else ref; s=N.split(b[2]); s[2]+=off
        print(f'{name:8s} {kind:5s} chi2={ch:9.2f} dchi2={ch-ref:7.2f} [bao,cmb,sn]={np.round(s,2)} wbc={b[1][N.nb+1]:.5f}',np.round(b[3][:3],3) if len(b)>3 else '',flush=True)
        if kind=='NEC':
            f=b[1][:N.nb]; assert np.diff(f).min()>-1e-9; print('   steps',f[0].round(4),[(round(float(N.lo[i]),2),round(float(f[i]-f[i-1]),4)) for i in range(1,N.nb) if f[i]-f[i-1]>1e-4][:10],flush=True)
    N.resid=old
if __name__=='__main__':
    for n in ['Union3','PP','Dovekie']: run(n)
