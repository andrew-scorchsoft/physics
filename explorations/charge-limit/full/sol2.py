import numpy as np, ctypes, os, scipy.linalg as sl
lib=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'pt2.so'))
lib.setref.argtypes=[ctypes.c_void_p]; lib.setref.restype=None
dp=np.ctypeslib.ndpointer(dtype=float,flags='C')
lib.eval.argtypes=[ctypes.c_int,dp,dp,ctypes.c_double,ctypes.c_double,dp,dp]
lib.diags.argtypes=[ctypes.c_int,dp,dp,ctypes.c_double,dp]
EPS=1e-5
def radau(N):
    x=np.cos(2*np.pi*np.arange(N)/(2*N-1)); w=(1-x)/2; w[0]=0
    X=w[:,None]-w[None,:]+np.eye(N); lc=np.sum(np.log(np.abs(X)),1); sg=np.prod(np.sign(X),1)
    c=sg*np.exp(lc-lc.max()); D=(c[:,None]/c[None,:])/X; np.fill_diagonal(D,0); np.fill_diagonal(D,-D.sum(1))
    return w,D
def fdw(x0,xs,m):
    n=len(xs); A=np.vander(xs-x0,n,increasing=True).T; b=np.zeros(n); b[m]=[1,1,2][m]; return np.linalg.solve(A,b)
def fdmat(s,p):
    n=len(s); 
    D1=np.zeros((n,n)); D2=np.zeros((n,n))
    for i in range(n):
        j=min(max(i-p//2,0),n-p-1); h=s[j+1]-s[j]
        xs=(s[j:j+p+1]-s[i])/h
        D1[i,j:j+p+1]=fdw(0,xs,1)/h; D2[i,j:j+p+1]=fdw(0,xs,2)/h**2
    return D1,D2
class Prob:
    """2D: ns>1; 1D scale-invariant reduction: ns=1"""
    def __init__(o,nw=24,ns=1,s0=-7.,s1=12.,p=8,n=1.,Dl=2.,ir='N',kap=0.,sc=None,L=2.):
        o.nw,o.ns,o.n,o.D,o.ir,o.p=nw,ns,n,Dl,ir,p
        o.x,o.Dx=radau(nw); o.kap=kap
        if kap>0:
            y=1-o.x; o.w=1-np.sinh(kap*y)/np.sinh(kap); o.w[0]=0; o.Dw=o.Dx/(kap*np.cosh(kap*y)/np.sinh(kap))[:,None]
        else: o.w,o.Dw=o.x,o.Dx
        o.Dww=o.Dw@o.Dw
        if ns>1: 
            o.sc,o.L=sc,L
            if sc is None: o.s=np.linspace(s0,s1,ns)
            else: o.s=sc+L*np.sinh(np.linspace(np.arcsinh((s0-sc)/L),np.arcsinh((s1-sc)/L),ns)); o.s[0]=s0; o.s[-1]=s1
            o.D1,o.D2=fdmat(o.s,p)
        else: o.s=np.zeros(1); o.D1=o.D2=np.zeros((1,1))
        o.ref=None; o.wp=np.tile(np.where(o.w==0,EPS,o.w),ns)
    def setref(o,u):
        o.ref=None if u is None else np.ascontiguousarray(o.jets(u).reshape(-1,42)).copy()
    def vac(o):
        u=np.zeros((o.ns,o.nw,7)); u[:,:,[0,1,3,4]]=1; return u
    def prof(o,a):
        if o.ns==1: return np.array([a])
        return a*np.exp(o.s)/(1+np.exp(2*o.s))**(o.n/2)
    def jets(o,u):
        q=np.empty((o.ns,o.nw,7,6)); us=np.einsum('ij,jkl->ikl',o.D1,u); 
        q[...,0]=u;q[...,1]=us;q[...,2]=np.einsum('ij,kjl->kil',o.Dw,u);q[...,3]=np.einsum('ij,jkl->ikl',o.D2,u)
        q[...,4]=np.einsum('ij,kjl->kil',o.Dw,us);q[...,5]=np.einsum('ij,kjl->kil',o.Dww,u)
        q[:,0,:,0]+=EPS*q[:,0,:,2]; q[:,0,:,1]+=EPS*q[:,0,:,4]
        return q
    def pt(o,u,q2,jac=True):
        q=o.jets(u); np_=o.ns*o.nw; R=np.empty((np_,7)); J=np.empty((np_,7,42))
        lib.setref(None if o.ref is None else o.ref.ctypes.data_as(ctypes.c_void_p))
        lib.eval(np_,np.ascontiguousarray(q.reshape(-1,42)),o.wp,q2,o.D,R,J); return R.reshape(o.ns,o.nw,7),J.reshape(o.ns,o.nw,7,7,6)
    def system(o,u,a,q2,hair=True):
        R,J=o.pt(u,q2); ns,nw=o.ns,o.nw; hw=o.p; nb=7*nw
        I=np.eye(nw); I0=I.copy(); I0[0]+=EPS*o.Dw[0]
        # dense block rows: list of dict j->block
        rows=[]
        pr=o.prof(a); vac=np.array([1,1,0,1,1])
        for i in range(ns):
            Ji=J[i]
            def blk(cf,M): # cf[w,eq,f], M[w,w']
                return np.einsum('wef,wv->wevf',cf,M).reshape(nb,nb)
            js=np.nonzero((o.D2[i]!=0)|(o.D1[i]!=0)|(np.arange(ns)==i))[0]; d={}
            b0=blk(Ji[...,0],I0)+blk(Ji[...,2],o.Dw)+blk(Ji[...,5],o.Dww)
            b1=blk(Ji[...,1],I0)+blk(Ji[...,4],o.Dw); b3=blk(Ji[...,3],I)
            for j in js:
                B=o.D1[i,j]*b1+o.D2[i,j]*b3
                if j==i: B=B+b0
                d[j]=B
            r=R[i].copy()
            # w=0 Dirichlet
            for k in range(6):
                for j in js: d[j][k]=0
                d[i][k,k]=1; r[0,k]=u[i,0,k]-(vac[k] if k<5 else pr[i])
            if not hair:
                for w in range(nw):
                    k=w*7+6
                    for j in js: d[j][k]=0
                    d[i][k,k]=1; r[w,6]=u[i,w,6]
            if ns>1 and i in (0,ns-1):
                for w in range(nw):
                    for k in range(7):
                        if w==0 and k<6: continue
                        if k==6 and not hair: continue
                        row=w*7+k
                        for j in js: d[j][row]=0
                        if i==0:
                            if k<5: d[i][row,row]=1; r[w,k]=u[i,w,k]-vac[k]
                            else:
                                lam=1. if k==5 else o.D
                                for j in js: d[j][row,row]=o.D1[i,j]-(lam if j==i else 0)
                                r[w,k]=o.D1[i]@u[:,w,k]-lam*u[i,w,k]
                        else:
                            if o.ir=='D' : 
                                tgt=vac[k] if k<5 else 0
                                d[i][row,row]=1; r[w,k]=u[i,w,k]-tgt
                            else:
                                for j in js: d[j][row,row]=o.D1[i,j]
                                r[w,k]=o.D1[i]@u[:,w,k]
            rows.append((d,r.reshape(-1)))
        return rows
    def solve(o,rows,rhs2=None):
        """block tridiagonal solve; returns du (and second solve for extra rhs)"""
        ns=o.ns; nb=7*o.nw; g=max(1,(o.p+2)//2)
        ng=max(1,ns//g); ed=[k*g for k in range(ng)]+[ns]
        nr=1 if rhs2 is None else 1+rhs2.shape[1]
        gi=np.zeros(ns,int)
        for k in range(ng): gi[ed[k]:ed[k+1]]=k
        X=[];Y=[]
        for k in range(ng):
            m=(ed[k+1]-ed[k])*nb
            A=np.zeros((m,m));C=np.zeros((m,(ed[k+2]-ed[k+1])*nb)) if k<ng-1 else None
            L=np.zeros((m,(ed[k]-ed[k-1])*nb)) if k else None; b=np.zeros((m,nr))
            for i in range(ed[k],ed[k+1]):
                d,r=rows[i]; ri=(i-ed[k])*nb; b[ri:ri+nb,0]=-r
                if rhs2 is not None: b[ri:ri+nb,1:]=rhs2[i*nb:(i+1)*nb]
                for j,B in d.items():
                    kk=gi[j]; T={k:A,k-1:L,k+1:C}[kk]; cj=(j-ed[kk])*nb; T[ri:ri+nb,cj:cj+nb]=B
            if k: A-=L@X[-1]; b-=L@Y[-1]
            # row scaling
            sc=1/np.maximum(np.abs(A).max(1),1e-300); 
            lu=sl.lu_factor(A*sc[:,None],check_finite=False)
            if k<ng-1: X.append(sl.lu_solve(lu,C*sc[:,None],check_finite=False))
            Y.append(sl.lu_solve(lu,b*sc[:,None],check_finite=False))
        out=[None]*ng; out[-1]=Y[-1]
        for k in range(ng-2,-1,-1): out[k]=Y[k]-X[k]@out[k+1]
        return np.concatenate(out)
    def newton(o,u,a,q2,hair=True,tol=1e-9,itmax=12,verb=False,damp=True):
        u=u.copy(); last=None
        for it in range(itmax):
            du=o.solve(o.system(u,a,q2,hair))[:,0].reshape(u.shape); m=(np.abs(du)/(1+np.abs(u))).max()
            if verb: print('   it',it,'du',m,flush=True)
            if not np.isfinite(m): return u,False
            f=min(1.,0.5/m) if damp else 1.
            u+=f*du
            if m<tol: return u,True
            if last is not None and m<3e-6 and m>0.2*last: return u,True
            if (it>5 and m>2) or (it>2 and last is not None and m>4*last and m>.3): return u,False
            last=m
        return u,False
    def diag(o,u):
        q=o.jets(u); out=np.empty((o.ns*o.nw,5)); lib.setref(None if o.ref is None else o.ref.ctypes.data_as(ctypes.c_void_p)); lib.diags(o.ns*o.nw,np.ascontiguousarray(q.reshape(-1,42)),o.wp,o.D,out)
        return out.reshape(o.ns,o.nw,5)
    def scalar_eig(o,u,k=1,q2g=None,irb='D',lam=None):
        """linear scalar on background u: q^2 eigenvalues. L Phi = q^2 A^2 Phi. lam: 1D mode rho^lam"""
        import scipy.sparse as sp, scipy.sparse.linalg as spl
        R0,J0=o.pt(u*np.array([1,1,1,1,1,1,0]),0.); R1,J1=o.pt(u*np.array([1,1,1,1,1,1,0]),1.)
        c0=J0[:,:,6,6,:]; c1=J0[:,:,6,6,0]-J1[:,:,6,6,0]
        nw=o.nw; I=np.eye(nw); I0=I.copy(); I0[0]+=EPS*o.Dw[0]
        if o.ns==1:
            c=c0[0]; L=c[:,0,None]*I0+c[:,2,None]*o.Dw+c[:,5,None]*o.Dww+lam*(c[:,1,None]*I0+c[:,4,None]*o.Dw)+lam**2*c[:,3,None]*I
            e=sl.eig(L,np.diag(c1[0])); 
            v=e[0]; g=np.isfinite(v)&(np.abs(v.imag)<1e-6*(1+np.abs(v)))&(v.real>0)&(v.real<1e4); i=np.argsort(v.real+np.where(g,0,1e9)); return np.sort(v[g].real)[:k],np.real(e[1][:,i[0]])
        ns=o.ns; dg=lambda c:sp.diags(c.reshape(-1)); k_=lambda A,B:sp.kron(sp.csr_matrix(A),sp.csr_matrix(B),format='csr')
        Is=np.eye(ns)
        L=dg(c0[:,:,0])@k_(Is,I0)+dg(c0[:,:,1])@k_(o.D1,I0)+dg(c0[:,:,2])@k_(Is,o.Dw)+dg(c0[:,:,3])@k_(o.D2,I)+dg(c0[:,:,4])@k_(o.D1,o.Dw)+dg(c0[:,:,5])@k_(Is,o.Dww)
        M=c1.copy(); L=L.tolil(); M[0]=0; M[-1]=0
        B0=k_(o.D1-o.D*np.eye(ns),I)[:nw]; B1=k_(np.eye(ns) if irb=='D' else o.D1,I)[-nw:]
        L=sp.vstack([B0,L[nw:-nw],B1]).tocsc()
        if q2g is None: q2g=0.0
        lu=spl.splu((L-q2g*dg(M)).tocsc()); op=spl.LinearOperator(L.shape,matvec=lambda x:lu.solve(M.reshape(-1)*x),dtype=float)
        v,V=spl.eigs(op,k=max(k,3),which='LM'); lamv=q2g+1/v; i=np.argsort(np.abs(1/v)); 
        return lamv[i][:k],np.real(V[:,i[0]]).reshape(ns,nw)
    def dparam(o,u,a,q2,which,hair=True):
        r=np.zeros_like(u)
        if which=='a': r[:,0,5]=-o.prof(1.); return r
        R0,_=o.pt(u,0.); R1,_=o.pt(u,1.); r=R1-R0
        r[:,0,:6]=0
        if not hair: r[...,6]=0
        if o.ns>1: r[0]=0; r[-1]=0
        return r
    def tangent(o,u,a,q2,which,hair=True,ref=None,wt=1.):
        rows=o.system(u,a,q2,hair); z=o.solve(rows,-o.dparam(u,a,q2,which,hair).reshape(-1,1))[:,1]
        N=u.size/7; t=1/np.sqrt(1+wt*z@z/N); T=(z*t,t)
        if ref is not None and wt*T[0]@ref[0]/N+T[1]*ref[1]<0: T=(-T[0],-T[1])
        return T
    def arcstep(o,u,a,q2,T,ds,which='a',hair=True,wt=1.,tol=1e-9,itmax=10,verb=False):
        N=u.size/7; u1=u+ds*T[0].reshape(u.shape); p={'a':a,'q2':q2}; p1=dict(p); p1[which]+=ds*T[1]; last=None
        for it in range(itmax):
            rows=o.system(u1,p1['a'],p1['q2'],hair); S=o.solve(rows,-o.dparam(u1,p1['a'],p1['q2'],which,hair).reshape(-1,1))
            c=wt*T[0]@(u1-u).reshape(-1)/N+T[1]*(p1[which]-p[which])-ds
            dpv=-(c+wt*T[0]@S[:,0]/N)/(wt*T[0]@S[:,1]/N+T[1]); du=S[:,0]+dpv*S[:,1]
            m=max(np.abs(du).max(),abs(dpv)); 
            if verb: print('   arc',it,m,p1[which],flush=True)
            if not np.isfinite(m) or m>50: return u1,p1['a'],p1['q2'],False
            f=min(1.,1.0/m); u1+=f*du.reshape(u.shape); p1[which]+=f*dpv
            if m<tol or (last is not None and m<1e-6 and m>0.3*last): return u1,p1['a'],p1['q2'],True
            last=m
        return u1,p1['a'],p1['q2'],False
    def diagx(o,u,we=1-1e-4):
        """diagnostics including a point extrapolated to the axis"""
        q=o.jets(u); d=o.diag(u); X=2*o.x-1; xe=we if o.kap==0 else 1-np.arcsinh((1-we)*np.sinh(o.kap))/o.kap; V=np.polynomial.chebyshev.chebvander(X,o.nw-1); v=np.polynomial.chebyshev.chebvander(np.array([2*xe-1]),o.nw-1)
        c=np.linalg.solve(V.T,v[0]); qa=np.einsum('j,ijkl->ikl',c,q); out=np.empty((o.ns,5))
        lib.setref(None); lib.diags(o.ns,np.ascontiguousarray(qa.reshape(-1,42)),np.full(o.ns,we),o.D,out)
        return np.concatenate([d,out[:,None,:]],1), qa
