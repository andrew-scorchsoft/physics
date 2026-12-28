# classify eigenvectors: (1) residual of the equations WITHOUT gauge terms, (2) part that is not a pure gauge change
from ev import *
import op,time
from scipy.sparse.linalg import lsmr
import scipy.sparse as sp
def setup(f,Ns,Nx,m,kw):
    kw=dict(kw);op.SYM[0]=kw.pop('sym',2);op.DAMP[:]=kw.pop('damp',[0.,0.]);kw.setdefault('hyper',False);kw.setdefault('wR',0)
    b=Bg(f if '/' in f else D_+f+'.npz')
    if kw.pop('ads',0): b.u=0*b.u;b.J=0*b.J
    o=Op2(b,Ns,Nx,m,**kw);o0=Op2(b,Ns,Nx,m,gauge=0.,verb=False,**kw);o.M0s=o0.mats();o.rs0=o0.rowsc;o.D12=derivs(o);return o
def derivs(o):
    c=sp.csr_matrix;Nx,Ns=o.Nx,o.Ns;F=c(np.eye(Nx)[::-1]);I=sp.eye(Nx)
    DR=sp.kron(c(o.w1),I)+sp.kron(c(o.m1),F);DC=sp.kron(sp.eye(Ns),c(o.Dx));R=np.hypot(o.X,o.Y);C=o.X/R;s=o.Y/R
    d=sp.diags;return d(C)@DR+d(s*s/R)@DC, d(s)@DR-d(C*s/R)@DC
def comps16(o,V):
    """coordinate components of the perturbation from an eigenvector (m=0 or general)"""
    X=V.reshape(-1,o.nf);M=X.shape[0];out=np.zeros((16,M),complex);ix={(a,b):k for k,(a,b) in enumerate([(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)])}
    part={'t+':'t-','s+':'s-','++':'--','A+':'A-'}
    for j,n in enumerate(o.names):
        for nn in ([n,part[n]] if o.m==0 and n in part else [n]):
            for k,p in o.comps[nn].items():
                kk=ix[k] if isinstance(k,tuple) else {'r':14,'i':15}.get(k,10+k if not isinstance(k,str) else 0);out[kk]+=p[0]*X[:,j]
    return out
def classify(o,lam,V):
    M0,M1,M2=o.M0s;sc=np.repeat(1.,1)
    r=M0@V+lam*(M1@V)+lam*lam*(M2@V);
    a=abs(M0)@np.abs(V)+abs(lam)*(abs(M1)@np.abs(V))+abs(lam)**2*(abs(M2)@np.abs(V));
    H=comps16(o,V);g,dg=o.B[0],o.B[1];A,dA,rr,dr=o.B[3],o.B[4],o.B[6],o.B[7];DX,DY=o.D12;M=len(o.X);I=sp.identity(M);dgm=sp.diags;im=1j*o.m
    e=np.sqrt(np.abs(np.array([g[k,k] for k in range(4)])));e[1]=e[2]=np.sqrt(np.abs(g[1,1]))
    # xi^t=f0, xi^X=f1, xi^Y=Y f2, (xi^phi=f4 if m) , theta=f3
    pow_=o.rho**abs(o.m) if o.m else 1+0*o.X
    dm=[None,DX,DY,None];fs=[0,1,2,3];wf={0:1+0*o.Y,1:1+0*o.Y,2:o.Y,3:1+0*o.Y,'th':1+0*o.Y}
    un=[0,1,2,'th'] if o.m==0 else [0,1,2,3,'th']
    def dop(a,w): # d_a (w f)
        W=dgm(w*pow_ if o.m==0 else w)
        if a==0: return lam*W
        if a==3: return im*W
        extra=dgm(1.*(w is wf[2])*(a==2)+0*o.X)
        return W@dm[a]+extra
    rows=[];rhs=[];wt=np.sqrt(np.sin(np.arccos(np.clip(o.X/np.hypot(o.X,o.Y),-1,1)))+1e-3)
    ix=[(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
    for k,(a_,b_) in enumerate(ix):
        s=1/(e[a_]*e[b_]);row=[]
        for c in un:
            if c=='th': row.append(sp.csr_matrix((M,M)));continue
            t=dgm(dg[a_,b_,c]*wf[c])
            t=t+dgm(g[c,b_])@dop(a_,wf[c])+dgm(g[a_,c])@dop(b_,wf[c]);row.append(dgm(s)@t)
        rows.append(row);rhs.append(H[k]*s)
    for a_ in range(4):
        s=1/e[a_];row=[]
        for c in un:
            if c=='th': row.append(dgm(s)@dop(a_,wf['th']));continue
            row.append(dgm(s)@(dgm(dA[a_,c]*wf[c])+sum(dgm(A[k])@dop(a_,wf[c]) for k in (0,) if c==0)+sp.csr_matrix((M,M))))
        rows.append(row);rhs.append(H[10+a_]*s)
    rows.append([sp.csr_matrix((M,M)) if c=='th' else dgm(dr[c]*wf[c]) for c in un]);rhs.append(H[14])
    rows.append([dgm(o.bg.q*rr) if c=='th' else sp.csr_matrix((M,M)) for c in un]);rhs.append(H[15])
    L=sp.bmat(rows,format='csr');y=np.concatenate(rhs);cs=1/np.maximum(np.sqrt(np.asarray(abs(L).power(2).sum(0)).ravel()),1e-300)
    Lc=(L@dgm(cs)).tocsr();N_=(Lc.conj().T@Lc).toarray();N_=N_.real if np.abs(N_.imag).max()<1e-13 else N_;N_[np.diag_indices_from(N_)]+=1e-13
    import scipy.linalg as sl;x=sl.solve(N_,Lc.conj().T@y,assume_a='pos');x=x+sl.solve(N_,Lc.conj().T@(y-Lc@x),assume_a='pos')
    f=y-L@(cs*x);n=lambda v:np.sqrt((np.abs(v)**2).sum())
    return np.linalg.norm(r)/np.linalg.norm(a),n(f)/n(y),n(f[14*M:15*M])/n(f[:10*M]),n(y[14*M:15*M])/n(y[:10*M])
if __name__=='__main__':
    f=sys.argv[1];Ns,Nx,m=[int(x) for x in sys.argv[2].split(',')];kw=eval('dict(%s)'%sys.argv[3]);sh=[complex(x) for x in sys.argv[4].split(',')];kk=int(sys.argv[5]) if len(sys.argv)>5 else 10;t0=time.time()
    o=setup(f,Ns,Nx,m,kw);print(f,'De %g q/qW %.5f a %.5f grid %d,%d m=%d %s'%(o.bg.De,o.bg.q/o.bg.De,o.bg.a,Ns,Nx,m,sys.argv[3]),flush=True)
    for s in sh:
        s=s if s.imag else s.real
        l,V=eigs_near(o,s,kk);print('shift',s)
        for k in range(len(l)):
            if l[k].real<2e-3 or l[k].imag<-1e-6: continue
            c=classify(o,l[k],V[:,k]);print('   %8.4f%+8.4fi  residual without gauge terms %.1e  non-gauge fraction %.3f  scalar/metric of it %.2f'%(l[k].real,l[k].imag,*c[:3]),flush=True)
    print('time %.0f'%(time.time()-t0))
