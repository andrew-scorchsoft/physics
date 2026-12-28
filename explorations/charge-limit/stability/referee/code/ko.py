# Op (ln R, z/R) + grid-scale dissipation gamma*F*u_T (F projects on the shortest waves the grid holds)
from ev import *
import op
class KO(Op):
    def __init__(o,*a,ks=0.,kx=0.,sel=None,r=8,**k):
        super().__init__(*a,**k);Ns,Nx,nf=o.Ns,o.Nx,o.nf
        if sel is not None:
            ix=[o.names.index(n) for n in sel];o.K=o.K[:,ix][:,:,ix];o.names=[o.names[i] for i in ix];o.nf=nf=len(ix)
        bT=np.array([o.K[9,e,e] for e in range(nf)]);ass=np.array([o.K[4,e,e] for e in range(nf)]);axx=np.array([o.K[6,e,e] for e in range(nf)])
        ds=np.gradient(o.sf)[1:];ds=np.repeat(ds,Nx);sg=np.sign(bT)
        o.gs=ks*sg*np.sqrt(np.abs(bT*ass))/ds
        # xi: modal filter on the Chebyshev-Radau grid in the computational coordinate
        x=-np.cos(2*np.pi*np.arange(Nx+1)/(2*Nx+1));V=np.polynomial.chebyshev.chebvander(x,Nx);F=V@np.diag((np.arange(Nx+1)/Nx)**r)@np.linalg.inv(V)
        o.Fx=F[1:,1:];loc=1/np.gradient(np.r_[o.xif])[1:];o.gx=kx*sg*np.sqrt(np.abs(bT*axx))*np.tile(loc,Ns)
        # s: -delta^6/64 in index space (one-sided rows: none in the last three)
        c=np.array([1,-6,15,-20,15,-6,1.])*-1/64;G=np.zeros((Ns,Ns+7))
        for i in range(Ns): G[i,i+1:i+8]=c      # columns: index -3..Ns+3 of full grid shifted; full index j -> col j+3 ; row i is full index i+1
        G=G[:,4:4+Ns];G[-3:]=0;o.Gs=G
    def band(o,wt):
        A,kl,ku=super().band(wt)
        if wt[1]!=0:
            nf,Nx,Ns=o.nf,o.Nx,o.Ns;nb=nf*Nx;gs=o.gs.reshape(nf,Ns,Nx);gx=o.gx.reshape(nf,Ns,Nx);e=np.arange(nf);x=np.arange(Nx)
            for i in range(Ns):
                for j in range(max(0,i-3),min(Ns,i+4)):
                    if o.Gs[i,j]==0: continue
                    for xx in range(Nx): A[kl+ku+(i-j)*nb,j*nb+xx*nf+e]+=wt[1]*o.Gs[i,j]*gs[:,i,xx]
                for xr in range(Nx):
                    for xc in range(Nx): A[kl+ku+(xr-xc)*nf,i*nb+xc*nf+e]+=wt[1]*o.Fx[xr,xc]*gx[:,i,xr]
        return A,kl,ku
    def mats(o):
        import scipy.sparse as sp
        if hasattr(o,'_m'): return o._m
        M0,M1,M2=super().mats();nf,Nx,Ns=o.nf,o.Nx,o.Ns;I=sp.eye(Nx);If=sp.eye(nf)
        dg=lambda g:sp.diags(g.reshape(nf,-1).T.ravel())
        M1=M1+dg(o.gs)@sp.kron(sp.kron(sp.csr_matrix(o.Gs),I),If)+dg(o.gx)@sp.kron(sp.kron(sp.eye(Ns),sp.csr_matrix(o.Fx)),If)
        o._m=(M0,M1.tocsr(),M2);return o._m
def build(f,N,m,kw):
    kw=dict(kw);op.SYM[0]=kw.pop('sym',0);op.DAMP[:]=kw.pop('damp',[0.,0.]);op.CUT[:]=(kw.pop('cut',[0.,.4,1.])+[0])[:4];ads=kw.pop('ads',0);b=Bg(f if '/' in f else D_+f+'.npz')
    if ads: b.u=0*b.u;b.J=0*b.J
    b.q=b.q*kw.pop('qf',1.)
    d=dict(smin=-2.5,smax=5.5,wR=1.5,kap=4.,eps=.08,verb=False);d.update(kw);return KO(b,N[0],N[1],m,**d)
def roots(f,N,m,kw,sh,k=10,lo=.004):
    t0=time.time();o=build(f,N,m,kw);all_=[]
    # consistency of band and sparse forms
    x=np.random.default_rng(0).normal(size=o.Ns*o.Nx*o.nf);M=o.mats();y=LU(*shift(o,.7)).solve(M[0]@x+.7*(M[1]@x)+.49*(M[2]@x));ce=np.abs(y-x).max()
    print('##',f,N,'m',m,kw,'selfcheck %.0e'%ce,'%.0fs'%(time.time()-t0),flush=True)
    for s in sh:
        s=s if complex(s).imag else complex(s).real
        l,V=eigs_near(o,s,k);X=np.abs(V).reshape(o.Ns,o.Nx,o.nf,V.shape[1])*np.array([o.rho**powr(n,m) for n in o.names]).T.reshape(o.Ns,o.Nx,o.nf,1)
        rad=abs(1/ (1/np.abs(l-s)).min()) if len(l) else 0
        out=[]
        for j in range(len(l)):
            if l[j].real>lo and l[j].imag>-1e-9:
                i=np.unravel_index(X[...,j].argmax(),X.shape[:3]);out.append('%.3f%+.3fi R=%.2f xi=%.3f %s'%(l[j].real,l[j].imag,np.exp(o.s[i[0]]),o.xi[i[1]],o.names[i[2]]))
        print('  shift',s,'covers radius %.2f:'%rad,'; '.join(out) or 'none',flush=True)
    print('  %.0fs'%(time.time()-t0),flush=True);return o
if __name__=='__main__': exec(sys.argv[1])
