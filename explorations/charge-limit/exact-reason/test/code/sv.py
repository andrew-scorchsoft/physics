import os
os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np, ctypes, scipy.linalg as sl, time
lib=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'pt.so'))
dp=np.ctypeslib.ndpointer(dtype=float,flags='C'); cd=ctypes.c_double
lib.evalj.argtypes=[ctypes.c_int,dp,dp,dp,ctypes.c_void_p,cd,cd,cd,dp,dp,dp]
lib.diags.argtypes=[ctypes.c_int,dp,dp,dp,ctypes.c_void_p,cd,cd,cd,dp,dp]
def radau(N):
    x=np.cos(2*np.pi*np.arange(N)/(2*N-1)); w=(1-x)/2; w[0]=0
    X=w[:,None]-w[None,:]+np.eye(N); lc=np.sum(np.log(np.abs(X)),1); sg=np.prod(np.sign(X),1)
    c=sg*np.exp(lc-lc.max()); D=(c[:,None]/c[None,:])/X; np.fill_diagonal(D,0); np.fill_diagonal(D,-D.sum(1)); return w,D
def fdw(x0,xs):
    # Fornberg weights, derivs 0..2
    n=len(xs); c=np.zeros((n,3)); c1=1.; c4=xs[0]-x0; c[0,0]=1
    for i in range(1,n):
        mn=min(i,2); c2=1.; c5=c4; c4=xs[i]-x0
        for j in range(i):
            c3=xs[i]-xs[j]; c2*=c3
            if j==i-1:
                for k in range(mn,0,-1): c[i,k]=c1*(k*c[i-1,k-1]-c5*c[i-1,k])/c2
                c[i,0]=-c1*c5*c[i-1,0]/c2
            for k in range(mn,0,-1): c[j,k]=(c4*c[j,k]-k*c[j,k-1])/c3
            c[j,0]=c4*c[j,0]/c3
        c1=c2
    return c
def fdmat(s,p):
    n=len(s); D1=np.zeros((n,n)); D2=np.zeros((n,n))
    for i in range(n):
        j=min(max(i-p//2,0),n-p-1); c=fdw(s[i],s[j:j+p+1]); D1[i,j:j+p+1]=c[:,1]; D2[i,j:j+p+1]=c[:,2]
    return D1,D2
import json as _j
TERMS=_j.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','field.json')))['terms_c_b_p']   # used when n<0
class P2:
    def __init__(o,nw=24,ns=70,s0=-4.,s1=7.,sc=.3,L=1.,kap=4.,p=8,n=8.,Dl=8.,sP=0.3):
        o.__dict__.update(nw=nw,ns=ns,s0=s0,s1=s1,sc=sc,L=L,kap=kap,p=p,n=n,Dl=Dl,sP=sP)
        o.x,Dx=radau(nw); y=1-o.x; o.w=1-np.sinh(kap*y)/np.sinh(kap); o.w[0]=0; o.Dw=Dx/(kap*np.cosh(kap*y)/np.sinh(kap))[:,None]; o.Dww=o.Dw@o.Dw
        o.s=sc+L*np.sinh(np.linspace(np.arcsinh((s0-sc)/L),np.arcsinh((s1-sc)/L),ns)); o.D1,o.D2=fdmat(o.s,p)
        o.S=np.repeat(o.s,nw); o.W=np.tile(np.where(o.w==0,1e-3,o.w),ns); o.ref=None
        o.bw=0
        o.prof=np.exp(o.s-n/2*np.log1p(np.exp(2*o.s))) if n>0 else np.exp(o.s)*sum(c*np.exp(-pw/2*np.log1p(np.exp(2*(o.s-np.log(b))))) for c,b,pw in TERMS)
    def par(o): return dict(nw=o.nw,ns=o.ns,s0=o.s0,s1=o.s1,sc=o.sc,L=o.L,kap=o.kap,p=o.p,n=o.n,Dl=o.Dl,sP=o.sP)
    def vac(o): return np.zeros((o.ns,o.nw,7))
    def jets(o,u):
        q=np.empty((o.ns,o.nw,7,6)); sh=(o.ns,-1); us=(o.D1@u.reshape(sh)).reshape(u.shape)
        q[...,0]=u;q[...,1]=us;q[...,2]=np.einsum('ij,kjl->kil',o.Dw,u);q[...,3]=(o.D2@u.reshape(sh)).reshape(u.shape)
        q[...,4]=np.einsum('ij,kjl->kil',o.Dw,us);q[...,5]=np.einsum('ij,kjl->kil',o.Dww,u); return q
    def setref(o,u): o.ref=None if u is None else np.ascontiguousarray(o.jets(o.smooth(u)).reshape(-1,42)).copy()
    def smooth(o,u):
        T=np.polynomial.chebyshev.chebvander(2*o.x-1,int(o.nw*o.cut)-1); w=o.w; W2=w**2
        pr=lambda wt:(lambda B:B@np.linalg.pinv(B))(wt[:,None]*T)
        A=pr(W2); Bx=pr(W2*(1-w)); v=u.copy()
        for f,b in ((0,0),(1,0),(2,0),(4,0)): v[:,:,f]=b+(u[:,:,f]-b)@A.T
        v[:,:,3]=v[:,:,4]+(u[:,:,3]-u[:,:,4])@Bx.T
        if o.knot>0:
            from scipy.interpolate import BSpline
            m=int(o.ns/o.knot); t=np.linspace(0,1,o.ns); kn=np.r_[[0]*5,np.linspace(0,1,m-4),[1]*5]; B=BSpline.design_matrix(t,kn,5).toarray() if m>8 else np.eye(o.ns); S=B@np.linalg.pinv(B); v=(S@v.reshape(o.ns,-1)).reshape(v.shape)
        else:
            d=v-0; d[4:-4]=0
            for k,c in enumerate([1,-8,28,-56,70,-56,28,-8,1]): d[4:-4]+=c*v[k:o.ns-8+k]
            d[:4]=0;d[-4:]=0; v-=d/256
        v[...,5:]=0
        if o.iso>0:
            t=np.zeros_like(v); t[...,0]=v[...,0]; t[...,1]=t[...,3]=t[...,4]=-v[...,0]; v=o.iso*t+(1-o.iso)*v
        return v
    def pt(o,u,q2):
        N=o.ns*o.nw; R=np.empty((N,7)); J=np.empty((N,7,42)); Jq=np.empty((N,7)); q=np.ascontiguousarray(o.jets(u).reshape(-1,42))
        lib.evalj(N,q,o.S,o.W,None if o.ref is None else o.ref.ctypes.data,q2,o.Dl,o.sP,R,J,Jq); return R.reshape(o.ns,o.nw,7),J.reshape(o.ns,o.nw,7,7,6),Jq.reshape(o.ns,o.nw,7)
    def system(o,u,a,q2,hair=True,lin=False):
        """returns rows (list of (js,B[j])), residual, dR/da, dR/dq2"""
        R,J,Jq=o.pt(u,q2); ns,nw=o.ns,o.nw; nb=7*nw; I=np.eye(nw); vac=np.zeros(5); rows=[]; r=R.copy(); Ra=np.zeros_like(R); Rq=Jq.copy()
        diw=np.arange(nw)
        for i in range(ns):
            Ji=J[i]; j0=min(max(i-o.p//2,0),ns-o.p-1); js=np.arange(j0,j0+o.p+1)
            b0=np.einsum('wef,wv->wevf',Ji[...,2],o.Dw)+np.einsum('wef,wv->wevf',Ji[...,5],o.Dww); b0[diw,:,diw,:]+=Ji[...,0]
            b1=np.einsum('wef,wv->wevf',Ji[...,4],o.Dw); b1[diw,:,diw,:]+=Ji[...,1]
            b3=np.zeros_like(b1); b3[diw,:,diw,:]=Ji[...,3]
            B=np.empty((len(js),nw,7,nw,7))
            for k,j in enumerate(js): B[k]=o.D1[i,j]*b1+o.D2[i,j]*b3
            ki=i-j0; B[ki]+=b0
            if i==0 or i==ns-1:
                B[:]=0; Rq[i]=0
                for w in range(nw):
                    for k in range(5): B[ki,w,k,w,k]=1; r[i,w,k]=u[i,w,k]-vac[k]
                    lam=1. if i==0 else -1.
                    B[:,w,5,w,5]=o.D1[i,js]; B[ki,w,5,w,5]-=lam; r[i,w,5]=o.D1[i]@u[:,w,5]-lam*u[i,w,5]
                    B[:,w,6,w,6]=o.D1[i,js]; r[i,w,6]=o.D1[i]@u[:,w,6]
            # boundary w=0
            B[:,0]=0; Rq[i,0]=0
            for k in range(6): B[ki,0,k,0,k]=1; r[i,0,k]=u[i,0,k]-(vac[k] if k<5 else a*o.prof[i])
            Ra[i,0,5]=-o.prof[i]
            B[ki,0,6,:,6]=o.Dw[0]; r[i,0,6]=o.Dw[0]@u[i,:,6]
            if not hair:
                B[:,:,6]=0; r[i,:,6]=u[i,:,6]; Rq[i,:,6]=0
                for w in range(nw): B[ki,w,6,w,6]=1
            rows.append((js,B.reshape(len(js),nb,nb)))
        return rows,r,Ra,Rq
    def factor(o,rows):
        ns=o.ns; nb=rows[0][1].shape[1]; g=(o.p+2)//2; ng=max(1,ns//g); ed=[k*g for k in range(ng)]+[ns]; gi=np.zeros(ns,int)
        for k in range(ng): gi[ed[k]:ed[k+1]]=k
        F=[]; X=None; sg=1.
        for k in range(ng):
            m=(ed[k+1]-ed[k])*nb; A=np.zeros((m,m),order='F'); C=np.zeros((m,(ed[k+2]-ed[k+1])*nb),order='F') if k<ng-1 else None; Lm=np.zeros((m,(ed[k]-ed[k-1])*nb),order='F') if k else None
            for i in range(ed[k],ed[k+1]):
                js,B=rows[i]; ri=(i-ed[k])*nb
                for t,j in enumerate(js):
                    kk=gi[j]; 
                    if not (abs(o.D1[i,j])>0 or i==j or abs(o.D2[i,j])>0): continue
                    T={k:A,k-1:Lm,k+1:C}[kk]; cj=(j-ed[kk])*nb; T[ri:ri+nb,cj:cj+nb]=B[t]
            if k:
                nz=np.nonzero(np.abs(Lm).max(0)>0)[0]; A-=Lm[:,nz]@X[nz]
            sc=1/np.maximum(np.abs(A).max(1),1e-300); A*=sc[:,None]; lu=sl.lu_factor(A,overwrite_a=True,check_finite=False)
            piv=lu[1]; sg*=np.prod(np.sign(np.diag(lu[0])))*(-1)**np.count_nonzero(piv!=np.arange(m))
            X=sl.lu_solve(lu,C*sc[:,None],overwrite_b=True,check_finite=False) if k<ng-1 else None
            F.append((lu,sc,Lm,X))
        o.detsign=sg
        return ed,nb,F
    def solve(o,fac,b):
        ed,nb,F=fac; b=b.reshape(o.ns*nb,-1); Y=[]
        for k,(lu,sc,Lm,X) in enumerate(F):
            y=b[ed[k]*nb:ed[k+1]*nb].copy()
            if k: y-=Lm@Y[-1]
            Y.append(sl.lu_solve(lu,y*sc[:,None],check_finite=False))
        for k in range(len(F)-2,-1,-1): Y[k]=Y[k]-F[k][3]@Y[k+1]
        return np.concatenate(Y)
    def row(o,Ji,i):
        ns,nw=o.ns,o.nw; nb=7*nw; diw=np.arange(nw); j0=min(max(i-o.p//2,0),ns-o.p-1); js=np.arange(j0,j0+o.p+1)
        b0=np.einsum('wef,wv->wevf',Ji[...,2],o.Dw)+np.einsum('wef,wv->wevf',Ji[...,5],o.Dww); b0[diw,:,diw,:]+=Ji[...,0]
        b1=np.einsum('wef,wv->wevf',Ji[...,4],o.Dw); b1[diw,:,diw,:]+=Ji[...,1]
        b3=np.zeros_like(b1); b3[diw,:,diw,:]=Ji[...,3]
        B=np.empty((len(js),nw,7,nw,7))
        for k,j in enumerate(js): B[k]=o.D1[i,j]*b1+o.D2[i,j]*b3
        ki=i-j0; B[ki]+=b0
        if i==0 or i==ns-1:
            B[:]=0; lam=1. if i==0 else -1.
            for w in range(nw):
                for k in range(5): B[ki,w,k,w,k]=1
                B[:,w,5,w,5]=o.D1[i,js]; B[ki,w,5,w,5]-=lam; B[:,w,6,w,6]=o.D1[i,js]
        B[:,0]=0
        for k in range(6): B[ki,0,k,0,k]=1
        B[ki,0,6,:,6]=o.Dw[0]
        return js,B.reshape(len(js),nb,nb)
    def factorL(o,J):
        """same block LU as factor, rows built one at a time and couplings stored compactly"""
        ns=o.ns; nb=7*o.nw; g=(o.p+2)//2; ng=max(1,ns//g); ed=[k*g for k in range(ng)]+[ns]; gi=np.zeros(ns,int)
        for k in range(ng): gi[ed[k]:ed[k+1]]=k
        F=[]; X=None; sg=1.
        for k in range(ng):
            m=(ed[k+1]-ed[k])*nb; A=np.zeros((m,m),order='F'); C=np.zeros((m,(ed[k+2]-ed[k+1])*nb),order='F') if k<ng-1 else None; Lm=[]
            for i in range(ed[k],ed[k+1]):
                js,B=o.row(J[i],i); ri=(i-ed[k])*nb
                for t,j in enumerate(js):
                    if not (abs(o.D1[i,j])>0 or i==j or abs(o.D2[i,j])>0): continue
                    kk=gi[j]; cj=(j-ed[kk])*nb
                    if kk==k-1: Lm.append((ri,cj,B[t].copy()))
                    else: {k:A,k+1:C}[kk][ri:ri+nb,cj:cj+nb]=B[t]
            if k:
                nzp,Xp=F[-1][3]; Q=np.zeros((m,len(nzp)),order='F')
                for ri,cj,b in Lm: Q[ri:ri+nb]+=b@Xp[cj:cj+nb]
                A[:,nzp]-=Q; del Q
            sc=1/np.maximum(np.abs(A).max(1),1e-300); A*=sc[:,None]; lu=sl.lu_factor(A,overwrite_a=True,check_finite=False); sg*=np.prod(np.sign(np.diag(lu[0])))*(-1)**np.count_nonzero(lu[1]!=np.arange(m))
            if k<ng-1: nz=np.nonzero(np.abs(C).max(0)>0)[0]; C=np.asfortranarray(C[:,nz]*sc[:,None]); X=(nz,sl.lu_solve(lu,C,overwrite_b=True,check_finite=False)); C=None
            else: X=None
            F.append((lu,sc,Lm,X))
        o.detsign=sg; return ed,nb,F
    def solveL(o,fac,b):
        ed,nb,F=fac; b=b.reshape(o.ns*nb,-1); Y=[]
        for k,(lu,sc,Lm,X) in enumerate(F):
            y=b[ed[k]*nb:ed[k+1]*nb].copy()
            for ri,cj,B in Lm: y[ri:ri+nb]-=B@Y[-1][cj:cj+nb]
            Y.append(sl.lu_solve(lu,y*sc[:,None],check_finite=False))
        for k in range(len(F)-2,-1,-1): nz,X=F[k][3]; Y[k]=Y[k]-X@Y[k+1][nz]
        return np.concatenate(Y)
    def newton(o,u,a,q2,hair=True,tol=1e-8,itmax=12,verb=False):
        u=u.copy(); last=None
        for it in range(itmax):
            rows,r,_,_=o.system(u,a,q2,hair); du=o.solve(o.factor(rows),-r.reshape(-1,1)).reshape(u.shape); m=(np.abs(du)/(1+np.abs(u))).max()
            if verb: print('   it',it,'%.3e'%m,flush=True)
            if not np.isfinite(m): return u,False
            u+=min(1.,.5/m)*du
            if m<tol or (last is not None and m<1e-5 and m>.2*last): return u,True
            if it>5 and m>2: return u,False
            last=m
        return u,False
    c7=1.; cut=.45; knot=2.5; iso=0.
    def nrm(o): return o.ns*o.nw
    def om(o): return np.tile([1,1,1,1,1,1,o.c7],o.ns*o.nw)
    def tangent(o,u,a,q2,which='a',ref=None,fac=None,hair=True):
        rows,r,Ra,Rq=o.system(u,a,q2,hair); z=o.solve(o.factor(rows),-(Ra if which=='a' else Rq).reshape(-1,1))[:,0]; o.dsg=o.detsign
        om=o.om()**2; t=1/np.sqrt(1+(om*z)@z/o.nrm()); T=(z*t,t)
        if ref is not None and (om*T[0])@ref[0]/o.nrm()+T[1]*ref[1]<0: T=(-T[0],-T[1])
        return T
    def arc(o,u,a,q2,T,ds,which='a',tol=1e-8,itmax=8,verb=False,hair=True):
        N=o.nrm(); om=o.om(); T0=om**2*T[0]; u1=u+ds*T[0].reshape(u.shape); p={'a':a,'q2':q2}; p1=dict(p); p1[which]+=ds*T[1]; last=None
        for it in range(itmax):
            rows,r,Ra,Rq=o.system(u1,p1['a'],p1['q2'],hair); fac=o.factor(rows); S=o.solve(fac,np.stack([-r.reshape(-1),-(Ra if which=='a' else Rq).reshape(-1)],1))
            c=T0@(u1-u).reshape(-1)/N+T[1]*(p1[which]-p[which])-ds; dpv=-(c+T0@S[:,0]/N)/(T0@S[:,1]/N+T[1]); du=S[:,0]+dpv*S[:,1]
            m=max((om*np.abs(du)/(1+om*np.abs(u1.reshape(-1)))).max(),abs(dpv))
            if verb: print('   arc',it,'%.3e'%m,p1[which],flush=True)
            if not np.isfinite(m) or m>20: return u1,p1['a'],p1['q2'],False,None
            f=min(1.,.7/m); u1+=f*du.reshape(u.shape); p1[which]+=f*dpv
            if m<tol or (last is not None and m<3e-6 and m>.2*last):
                t=1/np.sqrt(1+(om**2*S[:,1])@S[:,1]/N); T1=(S[:,1]*t,t); o.dsg=o.detsign
                if T1[0]@T0/N+T1[1]*T[1]<0: T1=(-T1[0],-T1[1])
                return u1,p1['a'],p1['q2'],True,T1
            last=m
        return u1,p1['a'],p1['q2'],False,None
    def diag(o,u,q2,axis=True):
        """fields on nodes w>0 plus points extrapolated to near-axis; returns dict of (ns,nw) arrays, last column = axis"""
        q=o.jets(u)[:,1:]; W=o.w[1:]
        we=1-1e-7; xe=1-np.arcsinh((1-we)*np.sinh(o.kap))/o.kap; V=np.polynomial.chebyshev.chebvander(2*o.x-1,o.nw-1); c=np.linalg.solve(V.T,np.polynomial.chebyshev.chebvander(np.array([2*xe-1]),o.nw-1)[0])
        qa=np.einsum('j,ijkl->ikl',c,o.jets(u)); q=np.concatenate([q,qa[:,None]],1); W=np.append(W,we)
        N=o.ns*o.nw; R=np.empty((N,7)); dg=np.empty((N,12)); S=np.repeat(o.s,o.nw)
        rf=None
        if o.ref is not None:
            rr=o.ref.reshape(o.ns,o.nw,7,6); rf=np.ascontiguousarray(np.concatenate([rr[:,1:],np.einsum('j,ijkl->ikl',c,rr)[:,None]],1).reshape(-1,42))
        lib.diags(N,np.ascontiguousarray(q.reshape(-1,42)),S,np.tile(W,o.ns),None if rf is None else rf.ctypes.data,q2,o.Dl,o.sP,R,dg)
        d=dg.reshape(o.ns,o.nw,12); nm=['xi2','K','F2','Ric','Ric2','phi','gtt','gss','gpp','gww','gsw','A']; D={k:d[...,i] for i,k in enumerate(nm)}; D['W']=W; D['R']=R.reshape(o.ns,o.nw,7); return D
    def qmin(o,u,k=1,near=None):
        """smallest q^2 for scalar zero mode on scalar-free background u, with mode"""
        import scipy.sparse as sp, scipy.sparse.linalg as spl
        v=u.copy(); v[...,6]=0; R0,J0,_=o.pt(v,0.); R1,J1,_=o.pt(v,1.); c0=J0[:,:,6,6]; M=(J0-J1)[:,:,6,6,0].copy(); nw,ns=o.nw,o.ns
        dg=lambda c:sp.diags(c.reshape(-1)); kr=lambda A,B:sp.kron(sp.csr_matrix(A),sp.csr_matrix(B),format='csr'); I=np.eye(nw); Is=np.eye(ns)
        L=(dg(c0[:,:,0])+dg(c0[:,:,1])@kr(o.D1,I)+dg(c0[:,:,2])@kr(Is,o.Dw)+dg(c0[:,:,3])@kr(o.D2,I)+dg(c0[:,:,4])@kr(o.D1,o.Dw)+dg(c0[:,:,5])@kr(Is,o.Dww)).tolil()
        M[0]=0;M[-1]=0;M[:,0]=0
        L[:nw]=kr(o.D1,I)[:nw]; L[-nw:]=kr(o.D1,I)[-nw:]; B=kr(Is,o.Dw)
        for i in range(ns): L[i*nw]=B[i*nw]
        sg=(o.Dl**2*.7) if near is None else near; Mm=sp.diags(M.reshape(-1)); lu=spl.splu((L.tocsc()-sg*Mm).tocsc())
        e,V=spl.eigs(spl.LinearOperator(L.shape,matvec=lambda x:lu.solve(M.reshape(-1)*x),dtype=float),k=max(k,3),which='LM'); lam=sg+1/e; i=np.argsort(np.abs(1/e)); return lam[i].real,V[:,i[0]].real.reshape(ns,nw)
def lnP(P,s): return -P.Dl*np.log(np.cosh(s-P.sP))+.5*np.log1p(np.exp(2*(s-P.sP)))
def regrid(A,u,B):
    from scipy.interpolate import make_interp_spline
    V=np.polynomial.chebyshev.chebvander(2*A.x-1,A.nw-1); xo=1-np.arcsinh((1-B.w)*np.sinh(A.kap))/A.kap
    u=u.copy(); corr=lambda s:lnP(A,s)-lnP(B,s)
    u[...,6]*=np.exp(corr(A.s))[:,None]
    c=np.linalg.solve(V,u.transpose(1,0,2).reshape(A.nw,-1)); v=(np.polynomial.chebyshev.chebvander(2*xo-1,A.nw-1)@c).reshape(B.nw,A.ns,7).transpose(1,0,2)
    sA=np.arcsinh((A.s-A.sc)/A.L); sB=np.arcsinh((np.clip(B.s,A.s0,A.s1)-A.sc)/A.L); r=make_interp_spline(sA,v,k=7)(np.clip(sB,sA[0],sA[-1]))
    r[...,5]*=np.exp(np.minimum(B.s-A.s0,0)-np.maximum(B.s-A.s1,0))[:,None]; r[:,0,:5]=0; return r
def rep(P,u,a,q2,tag=''):
    d=P.diag(u,q2); I=slice(2,-2); K=d['K'][I]; i,j=np.unravel_index(K.argmax(),K.shape); s=P.s[I]; ax=d['phi'][I][:,-1]; k=np.abs(ax).argmax()
    O=u[:,0,6]*np.exp(lnP(P,P.s)-P.Dl*P.s); 
    dr=dict(a=a,q=np.sqrt(q2)/P.Dl,K=K.max(),sK=s[i],wK=d['W'][j],xi2=np.abs(d['xi2'][I][:,2:]).max(),F2=-d['F2'][I].min(),phi=np.abs(d['phi'][I]).max(),sphi=s[k],O0=O[1],smax=P.s[(np.abs(u[...,6]).max(1)).argmax()],gttz=(-d['gtt'][I][:,-1]*np.exp(2*s)).min(),Kax=K[:,-1].max())
    print(tag+' a=%.6f q=%.5f K=%.6g (s=%.2f w=%.4f; ax %.5g) xi2=%.1e F2=%.5g phi=%.5f(s=%.2f) O0=%.4g lapse=%.4g'%(a,dr['q'],dr['K'],dr['sK'],dr['wK'],dr['Kax'],dr['xi2'],dr['F2'],dr['phi'],dr['sphi'],dr['O0'],np.sqrt(abs(dr['gttz']))),flush=True); return dr
def save(f,P,u,a,q2,**k): np.savez(f,u=u,a=a,q2=q2,par=np.array([repr(P.par())]),**k)
def load(f):
    z=np.load(f); P=P2(**eval(str(z['par'][0]))); u=z['u']
    if '/v/' in os.path.abspath(f): u=u.copy(); u[...,2]*=np.exp(-.5*u[...,4])
    if 'w/sol' in os.path.abspath(f): u=u.copy(); u[...,[0,1,3,4]]=np.log(u[...,[0,1,3,4]]); u[...,2]*=np.exp(-.5*u[...,4])
    return P,u,float(z['a']),float(z['q2'])
# ---- Newton-Krylov with recycled block LU ----
def resj(o,u,a,q2):
    R,J,Jq=o.pt(u,q2); ns=o.ns; vac=np.zeros(5); r=R; Rq=Jq; Ra=np.zeros_like(R)
    us0=np.einsum('j,jkl->kl',o.D1[0],u); us1=np.einsum('j,jkl->kl',o.D1[-1],u)
    for i,us,lam in ((0,us0,1.),(ns-1,us1,-1.)): r[i,:,:5]=u[i,:,:5]-vac; r[i,:,5]=us[:,5]-lam*u[i,:,5]; r[i,:,6]=us[:,6]; Rq[i]=0
    r[:,0,:5]=u[:,0,:5]-vac; r[:,0,5]=u[:,0,5]-a*o.prof; r[:,0,6]=u[:,:,6]@o.Dw[0]; Rq[:,0]=0; Ra[:,0,5]=-o.prof
    return r,J,Ra,Rq
def Jv(o,J,v):
    v=v.reshape(o.ns,o.nw,7); q=o.jets(v); r=np.einsum('swefk,swfk->swe',J,q,optimize=False)
    for i,lam in ((0,1.),(o.ns-1,-1.)): us=q[i,:,:,1]; r[i]=v[i]; r[i,:,5]=us[:,5]-lam*v[i,:,5]; r[i,:,6]=us[:,6]
    r[:,0,:6]=v[:,0,:6]; r[:,0,6]=v[:,:,6]@o.Dw[0]; return r.reshape(-1)
class LU:
    fac=None; P=None; its=0
def ksolve(o,J,b,L,rtol,maxit=30):
    """left-preconditioned GMRES"""
    om=o.om(); M=lambda x:om*o.solveL(L.fac,x.reshape(-1,1))[:,0]; r=M(b.reshape(-1)); be=np.linalg.norm(r); 
    if be==0: return r/om,0,True
    V=[r/be]; H=np.zeros((maxit+1,maxit)); 
    for k in range(maxit):
        w=M(Jv(o,J,V[k]/om)); 
        for _ in range(2):
            for j in range(k+1): h=V[j]@w; H[j,k]+=h; w=w-h*V[j]
        H[k+1,k]=np.linalg.norm(w); V.append(w/H[k+1,k]); e=np.zeros(k+2); e[0]=be; y,_,_,_=np.linalg.lstsq(H[:k+2,:k+1],e,rcond=None); rs=np.linalg.norm(H[:k+2,:k+1]@y-e)/be
        if rs<rtol: break
    return sum(y[j]*V[j] for j in range(k+1))/om,k+1,rs<rtol
def refac(o,u,a,q2,L):
    _,J,_=o.pt(u,q2); L.fac=None; L.fac=o.factorL(J); L.P=id(o); L.n=o.nrm(); o.dsg=o.detsign; L.tot=getattr(L,'tot',0)+1
def arck(o,u,a,q2,T,ds,which,L,tol=1e-8,itmax=9,verb=False):
    N=o.nrm(); om=o.om(); T0=om**2*T[0]; u1=u+ds*T[0].reshape(u.shape); p={'a':a,'q2':q2}; p1=dict(p); p1[which]+=ds*T[1]; last=None; bad=(u1,p1['a'],p1['q2'],False,None)
    if L.fac is None or L.P!=id(o): refac(o,u,a,q2,L)
    for it in range(itmax):
        r,J,Ra,Rq=resj(o,u1,p1['a'],p1['q2']); Rp=Ra if which=='a' else Rq
        rt=1e-3 if last is None or last>1e-3 else 1e-2
        x,k1,ok1=ksolve(o,J,-r,L,rt); z,k2,ok2=ksolve(o,J,-Rp,L,1e-5)
        if not(ok1 and ok2) or max(k1,k2)>11:
            refac(o,u1,p1['a'],p1['q2'],L); x,k1,ok1=ksolve(o,J,-r,L,rt); z,k2,ok2=ksolve(o,J,-Rp,L,1e-5)
        c=T0@(u1-u).reshape(-1)/N+T[1]*(p1[which]-p[which])-ds; dpv=-(c+T0@x/N)/(T0@z/N+T[1]); du=x+dpv*z
        m=max((om*np.abs(du)/(1+om*np.abs(u1.reshape(-1)))).max(),abs(dpv))
        if verb: print('   arck',it,'%.3e'%m,p1[which],k1,k2,flush=True)
        if not np.isfinite(m) or m>20: return bad
        f=min(1.,.7/m); u1=u1+f*du.reshape(u.shape); p1[which]+=f*dpv
        if m<tol or (last is not None and m<1e-6 and m>.2*last):
            t=1/np.sqrt(1+(om**2*z)@z/N); T1=(z*t,t); T1=T1 if T1[0]@T0/N+T1[1]*T[1]>0 else (-T1[0],-T1[1]); L.its=(k1,k2); return u1,p1['a'],p1['q2'],True,T1
        last=m
    return bad
def opts(s):
    import ast
    return {k.arg:ast.literal_eval(k.value) for k in ast.parse('f(%s)'%s,mode='eval').body.keywords}
