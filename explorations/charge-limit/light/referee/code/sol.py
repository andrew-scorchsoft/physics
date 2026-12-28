import os,sys
for k in('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[k]='1'
HERE=os.path.dirname(os.path.abspath(__file__)); BASE=os.path.dirname(HERE)
os.environ['PYPARDISO_MKL_RT']=BASE+'/mkl/libmkl_rt.so.3'; os.environ['MKL_THREADING_LAYER']='SEQUENTIAL'
sys.path.append(BASE+'/pylib')
import numpy as np, ctypes, time, scipy.sparse as ss
from pypardiso import PyPardisoSolver
L=ctypes.CDLL(HERE+'/eq.so'); LD=np.longdouble; vp=ctypes.c_void_p; P=lambda a:a.ctypes.data_as(vp)
def cheb(N):
    "N+1 Lobatto points on [0,1] and D in long double"
    j=np.arange(N+1); th=LD(np.pi) ; pi=LD(4)*np.arctan(LD(1)); s=np.sin(pi*j.astype(LD)/(2*N))**2  # s=(1-cos)/2 in [0,1]
    c=np.ones(N+1,LD);c[0]=c[-1]=2;c*=(-1.0)**j
    # difference s_i-s_j by trig identity
    a=pi*j.astype(LD)/(2*N); dS=np.sin(a[:,None]+a[None,:])*np.sin(a[:,None]-a[None,:]); 
    D=np.where(np.eye(N+1,dtype=bool),0,(c[:,None]/c[None,:])/np.where(np.eye(N+1,dtype=bool),1,dS)); D=D-np.diag(D.sum(1)); return s,D
class Ax:
    def __init__(s,N,mp=None):
        "mp: function s->(x, dx/ds) long double, monotone 0..1"
        c,D=cheb(N); s.N=N
        if mp is None: x=c
        else:
            x,J=mp(c); x[0]=0;x[-1]=1; D=D/J[:,None]
        s.x=x; s.D=D; s.D2=D@D; s.Dd=D.astype(float); s.D2d=s.D2.astype(float)
        xx=x.astype(float); n=N+1; s.idx=np.zeros((n,3),int); s.w=np.zeros((3,n,3)) # FD: value, d1, d2
        for i in range(n):
            k=min(max(i-1,0),n-3); s.idx[i]=[k,k+1,k+2]; h=xx[k:k+3]-xx[i]
            V=np.array([[1,1,1],h,h**2/2]); s.w[:,i,:]=np.linalg.solve(V,np.eye(3)).T
        s.w[0]=(s.idx==np.arange(n)[:,None])
def sinhmap(yc,d,x0=0.,x1=1.):
    "clusters points around yc with width d"
    a=np.arcsinh((LD(x0)-yc)/LD(d)); b=np.arcsinh((LD(x1)-yc)/LD(d))
    return lambda s:(yc+LD(d)*np.sinh(a+(b-a)*s), LD(d)*(b-a)*np.cosh(a+(b-a)*s))
JS=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
class Grid:
    def __init__(g,Nx,Ny,mx=None,my=None):
        g.X=Ax(Nx,mx);g.Y=Ax(Ny,my);g.nx=Nx+1;g.ny=Ny+1;g.n=g.nx*g.ny
        g.xg=np.repeat(g.X.x[:,None],g.ny,1).ravel();g.yg=np.repeat(g.Y.x[None,:],g.nx,0).ravel()
        x,y=g.xg,g.yg; g.b_x1=x==1; g.b_y0=(y==0)&~g.b_x1; g.b_y1=(y==1)&~g.b_x1; g.b_x0=(x==0)&~g.b_y0&~g.b_y1&~g.b_x1
        g.bd=g.b_x1|g.b_y0|g.b_y1|g.b_x0; g.int=np.where(~g.bd)[0]
        # FD stencil tables
        ix=np.repeat(np.arange(g.nx),g.ny);iy=np.tile(np.arange(g.ny),g.nx)
        g.sten=(g.X.idx[ix][:,:,None]*g.ny+g.Y.idx[iy][:,None,:]).reshape(g.n,9)
        g.W=np.stack([(g.X.w[a][ix][:,:,None]*g.Y.w[b][iy][:,None,:]).reshape(g.n,9) for a,b in JS]) #6,n,9
        rows=(np.arange(g.n)[:,None,None,None]*7+np.arange(7)[None,:,None,None]);cols=g.sten[:,None,:,None]*7+np.arange(7)[None,None,None,:]
        rows,cols=np.broadcast_arrays(rows,cols); g.rc=(rows.ravel(),cols.ravel())
        # boundary linear conditions B[e][f][k][n]
        B=np.zeros((7,7,6,g.n)); 
        for m in(g.b_x1,g.b_y0,g.b_y1):
            for f in range(6): B[f,f,0,m]=1
        B[6,6,1,g.b_x1]=1; B[6,6,2,g.b_y0]=1; B[6,6,0,g.b_y1]=1
        for f in(0,1,3,5,6): B[f,f,1,g.b_x0]=1
        B[2,2,0,g.b_x0]=1; B[4,4,0,g.b_x0]=1; B[4,3,0,g.b_x0]=-1
        g.B=B; g.C=B.copy(); g.setref(None)
    def setref(g,ur):
        if ur is None: ur=ads(g)
        g.ur=ur; g.Rj=np.ascontiguousarray(g.jets(ur)[:,:,g.int])
    def rhsb(g,a,n=8):
        r=np.zeros((7,g.n),LD)
        for m in(g.b_x1,g.b_y0,g.b_y1):
            for f in(0,1,3,4): r[f,m]=1
        r[5,g.b_x1]=LD(a)*(1-g.yg[g.b_x1]**2)**n; r[5,g.b_y0]=LD(a); return r
    def jets(g,u,dbl=False):
        ul=u.reshape(7,g.nx,g.ny); D=(g.X.Dd,g.X.D2d,g.Y.Dd,g.Y.D2d) if dbl else (g.X.D,g.X.D2,g.Y.D,g.Y.D2)
        J=np.empty((7,6,g.nx,g.ny),ul.dtype)
        for f in range(7):
            v=ul[f];J[f,0]=v;vx=D[0]@v;J[f,1]=vx;J[f,2]=v@D[2].T;J[f,3]=D[1]@v;J[f,4]=vx@D[2].T;J[f,5]=v@D[3].T
        return J.reshape(7,6,g.n)
    def resid(g,u,q,a,full=False):
        J=np.ascontiguousarray(g.jets(u)); I=g.int; Ji=np.ascontiguousarray(J[:,:,I]); xi=np.zeros(len(I),LD);K=np.zeros(len(I),LD);E=np.zeros((7,len(I)),LD)
        L.resid(len(I),P(g.xg[I].copy()),P(g.yg[I].copy()),P(Ji),P(g.Rj),ctypes.c_longdouble(q),ctypes.c_double(-2),P(E),P(xi),P(K))
        R=np.einsum('efkn,fkn->en',g.B,J)-g.rhsb(a); R[:,I]=E; g._J=J
        if full:
            k=np.full(g.n,24.);k[I]=K.astype(float);x2=np.zeros(g.n);x2[I]=xi.astype(float); return R,k,x2
        return R
    def jac(g,u,q):
        J=g.jets(u); I=g.int; Ji=np.ascontiguousarray(J[:,:,I]);C=np.zeros((7,7,6,len(I)));dq=np.zeros((7,len(I)))
        L.jacob(len(I),P(g.xg[I].copy()),P(g.yg[I].copy()),P(Ji),P(g.Rj),ctypes.c_double(float(q)),ctypes.c_double(-2),P(C),P(dq))
        g.C[...,I]=C; g.dq=np.zeros((7,g.n));g.dq[:,I]=dq
        g.da=-g.rhsb(1.).astype(float); g.da[:5]=0
    def pc(g):
        "assemble FD preconditioner, factor"
        v=np.einsum('efkn,kns->nesf',g.C,g.W,optimize=True)
        g.scale=1/np.abs(v).max(axis=(2,3)); v*=g.scale[:,:,None,None]
        A=ss.csr_matrix((v.ravel(),g.rc),shape=(7*g.n,)*2); A.sum_duplicates(); A.sort_indices()
        if not hasattr(g,'ps'): g.ps=PyPardisoSolver(mtype=11); g.ps.set_iparm(1,1); g.ps.set_iparm(2,2);g.ps.set_iparm(10,13);g.ps.set_iparm(11,1);g.ps.set_iparm(13,1)
        g.A=A; g.ps.factorize(A)
    def pcs(g,R): # R (7,n) unscaled rhs -> (7,n)
        b=(R.T*g.scale).ravel(); g.ps.set_phase(33); x=g.ps._call_pardiso(g.A,b[:,None]); return x.reshape(g.n,7).T
    def Jv(g,v): return np.einsum('efkn,fkn->en',g.C,g.jets(v,True),optimize=True)
def fgmres(A,M,b,tol,m=80,x0=None):
    "right-preconditioned GMRES"
    x=np.zeros_like(b) if x0 is None else x0.copy(); r=b-A(x) if x0 is not None else b.copy(); n0=np.linalg.norm(b); be=np.linalg.norm(r)
    if n0==0: return x,0,0
    V=[r/be];Z=[];H=np.zeros((m+1,m)); 
    for j in range(m):
        z=M(V[j]);Z.append(z);w=A(z)
        for _ in range(2):
            for i in range(j+1): h=V[i]@w;H[i,j]+=h;w=w-h*V[i]
        H[j+1,j]=np.linalg.norm(w);V.append(w/H[j+1,j]); e=np.zeros(j+2);e[0]=be
        y,*_=np.linalg.lstsq(H[:j+2,:j+1],e,rcond=None);rr=np.linalg.norm(e-H[:j+2,:j+1]@y)/n0
        if rr<tol: break
    for k in range(j+1): x=x+y[k]*Z[k]
    return x,j+1,rr
class Prob:
    "unknown: (u, lam) with lam=q or a, optional arclength row"
    def __init__(s,g,verbose=1): s.g=g;s.vb=verbose;s.fresh=False
    def newton(s,u,q,a,par=None,tan=None,ref=None,ds=0,tol=1e-9,maxit=12,ltol=1e-3,weight=None,refac=True,dmax=None):
        """par None: solve at fixed (q,a). par 'q'/'a': extra eq  <tan_u,(u-ref_u)>/n + tan_l*(lam-ref_l)=ds"""
        g=s.g;N=7*g.n;hist=[];t0=time.time(); s.ok=False
        for it in range(maxit):
            R=g.resid(u,q,a)
            lam=q if par=='q' else a
            c=0. if par is None else float((tan[0]*(u-ref[0])).sum()/g.n+tan[1]*(lam-ref[1])-ds)
            if not np.isfinite(R.astype(float)).all(): return u,q,a,False
            g.jac(u,q)
            if refac or it==0 or not hasattr(g,'scale'): g.pc()
            sc=g.scale.T
            rs=float(np.sqrt((((R*sc).astype(float))**2).mean())); 
            Jl=(g.dq if par=='q' else g.da)*sc if par else None
            nb=N+(1 if par else 0); b=np.empty(nb); b[:N]=-(R*sc).astype(float).ravel()
            if par:
                b[N]=-c; tu=tan[0]/g.n; wl=g.pcs(Jl/sc); sden=tan[1]-(tu*wl).sum()
                def A(v): 
                    vu=v[:N].reshape(7,-1); o=np.empty(nb); o[:N]=(g.Jv(vu)*sc+Jl*v[N]).ravel(); o[N]=(tu*vu).sum()+tan[1]*v[N]; return o
                def M(v):
                    z=g.pcs(v[:N].reshape(7,-1)/sc); l=(v[N]-(tu*z).sum())/sden; o=np.empty(nb);o[:N]=(z-l*wl).ravel();o[N]=l;return o
            else:
                A=lambda v:(g.Jv(v.reshape(7,-1))*sc).ravel(); M=lambda v:g.pcs(v.reshape(7,-1)/sc).ravel()
            d,ni,rr=fgmres(A,M,b,ltol)
            du=d[:N].reshape(7,-1); step=np.abs(du).max()
            fac=1. if step<3 else 3/step
            u=u+fac*du
            if par=='q': q=q+fac*d[N]
            if par=='a': a=a+fac*d[N]
            hist.append((rs,step,ni,rr))
            if s.vb>1: print(f'   it{it} res {rs:.2e} step {step:.2e} gm {ni} {rr:.1e} q {float(q)/2:.6f} a {float(a):.5f} t{time.time()-t0:.0f}',flush=True)
            if step<tol: s.ok=True;break
            if step>1e4 or not np.isfinite(step): break
        s.hist=hist; return u,q,a,s.ok
def ads(g):
    u=np.zeros((7,g.n),LD);u[[0,1,3,4]]=1;return u
def interp(g,u,g2):
    "barycentric interpolation from g to g2 in each direction (grid's own computational coordinate assumed; uses global polynomial in s)"
    def mat(A,B,mpA):
        s,_=cheb(A.N); t=mpA(B.x); w=np.ones(A.N+1,LD);w[0]=w[-1]=.5;w*=(-1.0)**np.arange(A.N+1)
        d=t[:,None]-s[None,:]; ex=np.abs(d)<1e-17; d=np.where(ex,1,d); M=w/d; M=M/M.sum(1)[:,None]; r=ex.any(1); M[r]=ex[r]; return M
    Mx=mat(g.X,g2.X,g.invx);My=mat(g.Y,g2.Y,g.invy)
    return np.stack([Mx@f.reshape(g.nx,g.ny)@My.T for f in u]).reshape(7,-1)
def mk(Nx,Ny,cx=None,cy=None):
    "cx=(xc,d), cy=(yc,d) sinh clustering, None=plain Chebyshev"
    g=Grid(Nx,Ny,None if cx is None else sinhmap(*cx),None if cy is None else sinhmap(*cy))
    def iv(c):
        if c is None: return lambda x:x
        yc,d=c; a=np.arcsinh((LD(0)-yc)/LD(d)); b=np.arcsinh((LD(1)-yc)/LD(d)); return lambda x:(np.arcsinh((x-yc)/LD(d))-a)/(b-a)
    g.invx=iv(cx);g.invy=iv(cy);g.spec=(Nx,Ny,cx,cy);return g
def diag(g,u,q,a):
    R,K,x2=g.resid(u,q,a,True); i=K.argmax(); J=g._J
    O2=float(u[6].reshape(g.nx,g.ny)[-1,0]); return dict(K=K[i],xK=float(g.xg[i]),yK=float(g.yg[i]),xi2=np.abs(x2).max(),O2=O2,Kf=K)
def save(fn,g,u,q,a,**k): np.savez(BASE+'/state/'+fn,u=u,q=q,a=a,spec=np.array(g.spec,dtype=object),ur=g.ur,**k)
def loadr(fn): return np.load(BASE+'/state/'+fn+'.npz',allow_pickle=True)['ur']
def load(fn):
    z=np.load(BASE+'/state/'+fn+'.npz',allow_pickle=True); return z['u'],float(z['q']),float(z['a']),tuple(z['spec'])
def Kpeak(g,u,q,a):
    "axis-extrapolated, interpolated peak of K; excludes nothing. returns K, y, plus min lapse factor info"
    R,K,x2=g.resid(u,q,a,True); K=K.reshape(g.nx,g.ny); x=g.X.x.astype(float); w=x[1:3]**2
    K0=(K[1]*w[1]-K[2]*w[0])/(w[1]-w[0]); N=g.ny-1; s=np.linspace(0,1,4001)
    j=np.arange(N+1);sn=np.sin(np.pi*j/(2*N))**2;c=np.ones(N+1);c[0]=c[-1]=.5;c*=(-1.)**j; dd=s[:,None]-sn; ex=np.abs(dd)<1e-14;dd[ex]=1;M=c/dd;f=(M@np.log(K0))/M.sum(1);r=ex.any(1);f[r]=ex[r]@np.log(K0)
    i=f[5:-5].argmax()+5; yc=float(np.interp(s[i],sn,g.Y.x.astype(float)))
    return float(np.exp(f[i])),yc,float(np.abs(x2).max()),float(u[6].reshape(g.nx,g.ny)[-1,0]),K
