# Referee's own solver: generic 4D tensor code + jets, complex-step Jacobian, dense Newton, paper's gauge
import os
for k in('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'): os.environ[k]='1'
import numpy as np, scipy.linalg as sl, sys, time
def cheb01(N):
    k=np.arange(N+1);x=np.sin(np.pi*k/(2*N))**2
    c=np.ones(N+1);c[0]=c[-1]=2;c=c*(-1.)**k
    a=np.pi*k/(2*N);d=np.sin(a[:,None]+a)*np.sin(a[:,None]-a);np.fill_diagonal(d,1)
    D=c[:,None]/c/d;np.fill_diagonal(D,0);D-=np.diag(D.sum(1));return x,D
class Jt:
    __slots__=('c',)
    def __init__(s,c): s.c=c   # list v,x,y,xx,xy,yy
    def __mul__(a,b):
        if not isinstance(b,Jt): return Jt([b*t for t in a.c])
        p,q=a.c,b.c
        return Jt([p[0]*q[0],p[1]*q[0]+p[0]*q[1],p[2]*q[0]+p[0]*q[2],p[3]*q[0]+2*p[1]*q[1]+p[0]*q[3],
          p[4]*q[0]+p[1]*q[2]+p[2]*q[1]+p[0]*q[4],p[5]*q[0]+2*p[2]*q[2]+p[0]*q[5]])
    __rmul__=__mul__
    def __add__(a,b):
        if not isinstance(b,Jt): return Jt([a.c[0]+b]+a.c[1:])
        return Jt([s+t for s,t in zip(a.c,b.c)])
    __radd__=__add__
    def inv(a):
        p=a.c;i=1/p[0]
        return Jt([i,-p[1]*i**2,-p[2]*i**2,2*p[1]**2*i**3-p[3]*i**2,2*p[1]*p[2]*i**3-p[4]*i**2,2*p[2]**2*i**3-p[5]*i**2])
def metric(X,Y,Q):
    "coords t,x,y,phi. returns g[a][b] jets, A, base profile"
    o=0*X+0*Q[0].c[0]; one=o+1
    x=Jt([X+o,one,o,o,o,o]);y=Jt([Y+o,o,one,o,o,o])
    sx=1+(-1)*(x*x);sy=1+(-1)*(y*y);tx=2+(-1)*(x*x);ty=2+(-1)*(y*y)
    om=(sx*sx).inv();yy=y*y
    Q1,Q2,Q3,Q4,Q5=Q[:5]
    gtt=(-1)*(om*sy*sy*Q1*(yy*ty).inv())
    c=4*(om*Q4*tx.inv());b=Q3*sy.inv()
    gxx=c;gxy=c*b;gyy=c*b*b+4*(om*Q2*(yy*sy*sy*ty*ty).inv())
    gpp=om*x*x*tx*Q5
    return gtt,gxx,gxy,gyy,gpp,(sx,yy*ty)
def tens(M):
    gtt,gxx,gxy,gyy,gpp=M;sh=gtt.c[0].shape;dt=gtt.c[0].dtype
    g=np.zeros((4,4)+sh,dt);d=np.zeros((4,4,4)+sh,dt);dd=np.zeros((4,4,4,4)+sh,dt)
    for (a,b,q) in((0,0,gtt),(1,1,gxx),(1,2,gxy),(2,1,gxy),(2,2,gyy),(3,3,gpp)):
        g[a,b]=q.c[0];d[1,a,b]=q.c[1];d[2,a,b]=q.c[2];dd[1,1,a,b]=q.c[3];dd[1,2,a,b]=dd[2,1,a,b]=q.c[4];dd[2,2,a,b]=q.c[5]
    gi=np.moveaxis(np.linalg.inv(np.moveaxis(g,(0,1),(-2,-1))),(-2,-1),(0,1))
    e=lambda s,*a:np.einsum(s,*a,optimize=True)
    GL=0.5*(e('bac...->abc...',d)+e('cab...->abc...',d)-d)  # Gamma_{a bc}
    G=e('ad...,dbc...->abc...',gi,GL)
    dGL=0.5*(e('ebac...->eabc...',dd)+e('ecab...->eabc...',dd)-dd)
    dG=e('ad...,edbc...->eabc...',gi,dGL-e('efd...,fbc...->edbc...',d,G))
    # R^a_{bcd}=d_c G^a_{db}-d_d G^a_{cb}+G^a_{ce}G^e_{db}-G^a_{de}G^e_{cb}
    R=e('cadb...->abcd...',dG);R=R-e('abcd...->abdc...',R)
    S=e('ace...,edb...->abcd...',G,G);R=R+S-e('abcd...->abdc...',S)
    return g,gi,d,G,dG,R
E4=lambda s,*a:np.einsum(s,*a,optimize=True)
def matter(X,Y,Qj,pw,q):
    o=0*X+0*Qj[0].c[0];one=o+1
    x=Jt([X+o,one,o,o,o,o]);y=Jt([Y+o,o,one,o,o,o])
    sx=1+(-1)*(x*x);w=(y*y)*(2+(-1)*(y*y))
    F=sx*sx*w
    if pw==4: F=F*F
    return Qj[5],F*Qj[6]
def source(g,gi,A,F,q,m2,nrm=2.):
    "RHS S_ab with R_ab+3g=S_ab. nrm=2: v2/v3 (4|DPhi|^2 action), nrm=1: v1"
    sh=A.c[0].shape;dt=np.result_type(g.dtype,A.c[0].dtype)
    f=np.zeros((4,4)+sh,dt);f[1,0]=A.c[1];f[2,0]=A.c[2];f[0,1]=-A.c[1];f[0,2]=-A.c[2]
    fu=E4('bc...,ab...->ac...',gi,f);T=E4('ac...,bc...->ab...',fu,f);f2=E4('ab...,ab...->...',gi,T)
    S=2*(T-g*f2/4)
    dF=np.zeros((4,)+sh,dt);dF[1]=F.c[1];dF[2]=F.c[2]
    # D_a Phi D_b Phi^dag + cc = 2(dF dF + q^2 A A F^2)
    AA=np.zeros((4,)+sh,dt);AA[0]=A.c[0]
    S=S+nrm*(2*(E4('a...,b...->ab...',dF,dF)+q**2*F.c[0]**2*E4('a...,b...->ab...',AA,AA)))+nrm*m2*g*F.c[0]**2
    return S,dF
def eqs(X,Y,J,q,m2=-2.,pw=2,nrm=2.,full=False):
    "J:(7,6,n). returns 7 residuals"
    Q=[Jt([J[f,k] for k in range(6)]) for f in range(7)]
    *M,_=metric(X,Y,Q);g,gi,d,G,dG,R=tens(M)
    o=0*J[0];one=o.copy();one[0]=1;ref=[one,one,o,one,one]
    *Mb,_=metric(X,Y,[Jt([r[k] for k in range(6)]) for r in ref]);gb,_,_,Gb,dGb,_=tens(Mb)
    A,F=matter(X,Y,Q,pw,q);S,dF=source(g,gi,A,F,q,m2,nrm)
    Ric=E4('cacb...->ab...',R)
    C=G-Gb;xi=E4('acd...,cd...->a...',C,gi)
    dgi=-E4('ac...,ecd...,db...->eab...',gi,d,gi)
    dxi=E4('eacd...,cd...->ea...',dG-dGb,gi)+E4('acd...,ecd...->ea...',C,dgi)
    # nabla_(a xi_b) = 1/2 L_xi g
    L=0.5*(E4('c...,cab...->ab...',xi,d)+E4('ac...,cb...->ab...',dxi,g)+E4('bc...,ac...->ab...',dxi,g))
    E=Ric+3*g-L-S
    sq=[M[0].c[0],M[4].c[0]]
    # Maxwell: 1/sqrt(-g) d_a(sqrt(-g) F^{a t}); scalar similarly, via Gamma contraction
    ddA=np.zeros((4,4)+g.shape[2:],g.dtype);ddF=ddA.copy()
    ddA[1,1],ddA[1,2],ddA[2,1],ddA[2,2]=A.c[3],A.c[4],A.c[4],A.c[5]
    ddF[1,1],ddF[1,2],ddF[2,1],ddF[2,2]=F.c[3],F.c[4],F.c[4],F.c[5]
    # nabla_a F_{bt}: F_{bt}=d_b A; nabla^a F_{a t}= g^{ab}(d_b F_{at}-G^c_{ba}F_{ct}-G^c_{bt}F_{ac})
    f=np.zeros((4,4)+g.shape[2:],g.dtype);f[1,0]=A.c[1];f[2,0]=A.c[2];f[0,1]=-A.c[1];f[0,2]=-A.c[2]
    nF=ddA-E4('cba...,c...->ba...',G,f[:,0])-E4('cb...,ac...->ba...',G[:,:,0],f)
    mx=E4('ab...,ba...->...',gi,nF)-2*q**2*F.c[0]**2*A.c[0]
    box=E4('ab...,ab...->...',gi,ddF)-E4('ab...,cab...,c...->...',gi,G,dF)-q**2*gi[0,0]*A.c[0]**2*F.c[0]-m2*F.c[0]
    out=np.stack([E[0,0]/g[0,0],E[1,1],E[1,2],E[2,2],E[3,3]/g[3,3],mx,box])
    if not full: return out
    return dict(E=out,g=g,gi=gi,R=R,Ric=Ric,S=S,G=G,dG=dG,xi2=E4('a...,ab...,b...->...',xi,g,xi),A=A,F=F,dF=dF,M=M,Q=Q)
def Kret(r):
    RL=E4('ae...,ebcd...->abcd...',r['g'],r['R']);gi=r['gi']
    RU=E4('ebcd...,bf...,cg...,dh...->efgh...',r['R'],gi,gi,gi)
    return E4('abcd...,abcd...->...',RL,RU)
def fmap(t,m):
    if m is None: return t.copy(),1+0*t
    c,d=m;a=np.arcsinh(-c/d);b=np.arcsinh((1-c)/d);x=c+d*np.sinh(a+(b-a)*t);x[t==0]=0;x[t==1]=1
    return x,d*(b-a)*np.cosh(a+(b-a)*t)
def finv(x,m):
    if m is None: return np.asarray(x)
    c,d=m;a=np.arcsinh(-c/d);b=np.arcsinh((1-c)/d);return np.clip((np.arcsinh((np.asarray(x)-c)/d)-a)/(b-a),0,1)
class Gr:
    dm=1.0
    def __init__(s,Nx,Ny,mx=None,my=None):
        s.sx,Dx=cheb01(Nx);s.sy,Dy=cheb01(Ny);s.mx,s.my=mx,my
        s.x,Jx=fmap(s.sx,mx);s.y,Jy=fmap(s.sy,my);Dx=Dx/Jx[:,None];Dy=Dy/Jy[:,None];s.nx,s.ny=Nx+1,Ny+1;s.n=s.nx*s.ny
        Ix,Iy=np.eye(s.nx),np.eye(s.ny);s.Dx,s.Dy=Dx,Dy
        s.D=[None,(Dx,Iy),(Ix,Dy),(Dx@Dx,Iy),(Dx,Dy),(Ix,Dy@Dy)]
        s.X,s.Y=[a.ravel() for a in np.meshgrid(s.x,s.y,indexing='ij')]
        s.bx1=s.X==1;s.by0=(s.Y==0)&~s.bx1;s.by1=(s.Y==1)&~s.bx1;s.bx0=(s.X==0)&~s.by0&~s.by1
        s.I=~(s.bx1|s.by0|s.by1|s.bx0)
    def jets(s,u):
        U=u.reshape(7,s.nx,s.ny);J=np.empty((7,6,s.n))
        for f in range(7):
            J[f,0]=U[f].ravel()
            for k in range(1,6): J[f,k]=(s.D[k][0]@U[f]@s.D[k][1].T).ravel()
        return J
    def mat(s,k,rows):
        if k==0: return np.eye(s.n)[rows]
        A,B=s.D[k];i,j=np.divmod(np.where(rows)[0],s.ny)
        return (A[i][:,:,None]*B[j][:,None,:]).reshape(len(i),-1)
    def system(s,u,q,a,n=8,nohair=False,jac=True):
        J=s.jets(u);I=s.I;Ji=J[:,:,I];X,Y=s.X[I],s.Y[I]
        N=s.n;R=np.zeros((7,N));R[:,I]=eqs(X,Y,Ji,q)
        A=np.zeros((7*N,7*N)) if jac else None
        if jac:
            Ms=[s.mat(k,I) for k in range(6)];ri=np.where(I)[0]
            blk=np.zeros((7,7,len(ri),N))
            for f in range(7):
                for k in range(6):
                    Jc=Ji.astype(complex);Jc[f,k]+=1e-30j
                    c=eqs(X,Y,Jc,q).imag/1e-30
                    for e in range(7):
                        if np.any(c[e]): blk[e,f]+=c[e][:,None]*Ms[k]
            for e in range(7):
                for f in range(7): A[np.ix_(e*N+ri,range(f*N,f*N+N))]=blk[e,f]
        def bc(e,f,k,m,val,co=1.):
            r=np.where(m)[0];R[e,r]+=co*J[f,k][r]-val
            if jac: A[e*N+r,f*N:(f+1)*N]+=co*s.mat(k,m)
        tgt=[1,1,0,1,1]
        for m in(s.bx1,s.by0,s.by1):
            for f in range(5): bc(f,f,0,m,tgt[f])
        bc(5,5,0,s.bx1,a*(1-s.Y[s.bx1]**2)**n);bc(5,5,0,s.by0,a);bc(5,5,0,s.by1,0)
        if nohair:
            R[6]=u.reshape(7,-1)[6]
            if jac: A[6*N:]=0;A[6*N+np.arange(N),6*N+np.arange(N)]=1
        else: bc(6,6,1,s.bx1,0);bc(6,6,2,s.by0,0);bc(6,6,0,s.by1,0);bc(6,6,1,s.bx0,0)
        for f in(0,1,3,5): bc(f,f,1,s.bx0,0)
        bc(2,2,0,s.bx0,0);bc(4,4,0,s.bx0,0);bc(4,3,0,s.bx0,0,-1.)
        return R,A
    def newton(s,u,q,a,tol=1e-9,maxit=15,vb=1,**k):
        for it in range(maxit):
            t=time.time();R,A=s.system(u,q,a,**k)
            sc=1/np.abs(A).max(1);A*=sc[:,None]
            d=sl.solve(A,-(R.ravel()*sc),overwrite_a=True,check_finite=False,assume_a='gen').reshape(u.shape)
            st=abs(d).max();fac=min(1,s.dm/st) if st>s.dm else 1
            u=u+fac*d
            if vb: print(f'   it{it} step {st:.2e} res {abs(R).max():.1e} Q7max {abs(u[6]).max():.4f} t{time.time()-t:.1f}',flush=True)
            if st<tol: return u,True
            if st>1e6 or not np.isfinite(st): return u,False
        return u,st<1e-6
def barm(xs,xt):
    N=len(xs)-1;w=(-1.)**np.arange(N+1);w[0]*=.5;w[-1]*=.5
    d=np.asarray(xt)[:,None]-xs;ex=abs(d)<1e-15;d[ex]=1;M=w/d;M/=M.sum(1)[:,None];r=ex.any(1);M[r]=ex[r];return M
def interp(g,u,h): 
    A,B=barm(g.sx,finv(h.x,g.mx)),barm(g.sy,finv(h.y,g.my));return np.stack([(A@f.reshape(g.nx,g.ny)@B.T).ravel() for f in u])
def at(g,u,X,Y):
    "jets of spectral interpolant at arbitrary points"
    A,B=barm(g.sx,finv(X,g.mx)),barm(g.sy,finv(Y,g.my));U=u.reshape(7,g.nx,g.ny);J=np.empty((7,6,len(X)))
    for f in range(7):
        for k in range(6):
            V=U[f] if k==0 else g.D[k][0]@U[f]@g.D[k][1].T
            J[f,k]=np.einsum('pi,ij,pj->p',A,V,B)
    return J
def ads(g): u=np.zeros((7,g.n));u[[0,1,3,4]]=1;return u
