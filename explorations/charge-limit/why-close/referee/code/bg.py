# Own static Einstein-Maxwell DeTurck solver, T=0, Poincare AdS4 polar coords.
# ds^2=(1/c^2)[-T e^{-2l}dt^2+A dl^2+B(dth+s F dl)^2+s^2 S dph^2], l=ln rho, c=cos th
import os
os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np, sys, scipy.linalg as sl
def cheb(N,a,b):
    x=np.cos(np.pi*np.arange(N+1)/N)[::-1]; w=np.ones(N+1); w[0]=w[-1]=.5; w*=(-1.)**np.arange(N+1)
    X=x[:,None]-x[None,:]+np.eye(N+1); D=(w[None,:]/w[:,None])/X; D-=np.diag(np.diag(D)); D-=np.diag(D.sum(1))
    return a+(b-a)*(x+1)/2, D*2/(b-a), w
class J:  # jet: v,l,t,ll,lt,tt
    __slots__=['d']
    def __init__(s,d): s.d=d
    def __add__(s,o):
        if isinstance(o,J): return J([a+b for a,b in zip(s.d,o.d)])
        return J([s.d[0]+o]+list(s.d[1:]))
    __radd__=__add__
    def __neg__(s): return J([-a for a in s.d])
    def __sub__(s,o): return s+(-o)
    def __rsub__(s,o): return (-s)+o
    def __mul__(s,o):
        if not isinstance(o,J): return J([a*o for a in s.d])
        a,b=s.d,o.d
        return J([a[0]*b[0],a[1]*b[0]+a[0]*b[1],a[2]*b[0]+a[0]*b[2],a[3]*b[0]+2*a[1]*b[1]+a[0]*b[3],
          a[4]*b[0]+a[1]*b[2]+a[2]*b[1]+a[0]*b[4],a[5]*b[0]+2*a[2]*b[2]+a[0]*b[5]])
    __rmul__=__mul__
    def inv(s):
        a=s.d; i=1/a[0]; i2=i*i; i3=i2*i
        return J([i,-a[1]*i2,-a[2]*i2,2*a[1]**2*i3-a[3]*i2,2*a[1]*a[2]*i3-a[4]*i2,2*a[2]**2*i3-a[5]*i2])
    def dl(s): a=s.d; z=0*a[0]; return J([a[1],a[3],a[4],z,z,z])
    def dt(s): a=s.d; z=0*a[0]; return J([a[2],a[4],a[5],z,z,z])
def metric(T,A,B,F,S,e,sn,ci2):
    z=J([0*e.d[0]]*6)
    g=[[z]*4 for _ in range(4)]
    g[0][0]=-(ci2*e*T); g[1][1]=ci2*(A+B*sn*sn*F*F); g[1][2]=g[2][1]=ci2*B*sn*F; g[2][2]=ci2*B; g[3][3]=ci2*sn*sn*S
    det=(g[1][1]*g[2][2]-g[1][2]*g[1][2]).inv()
    h=[[z]*4 for _ in range(4)]
    h[0][0]=g[0][0].inv(); h[3][3]=g[3][3].inv(); h[1][1]=g[2][2]*det; h[2][2]=g[1][1]*det; h[1][2]=h[2][1]=-(g[1][2]*det)
    return g,h,z
def chris(g,h,z):
    def d(a,x): return x.dl() if a==1 else x.dt() if a==2 else z
    dg=[[[d(a,g[b][c]) for c in range(4)] for b in range(4)] for a in range(4)]
    G=[[[None]*4 for _ in range(4)] for _ in range(4)]
    for a in range(4):
        for b in range(4):
            for c in range(b,4):
                x=z
                for e in ([a] if a in(0,3) else [1,2]):
                    x=x+h[a][e]*(dg[b][e][c]+dg[c][e][b]-dg[e][b][c])*0.5
                G[a][b][c]=G[a][c][b]=x
    return G,d
def resid(f,L,TH):  # f[k]=6 jets arrays; fields T,A,B,F,S,Ahat with A_t=Ahat
    o=np.ones_like(L); zz=0*L
    s,c=np.sin(TH),np.cos(TH)
    e=J([np.exp(-2*L),-2*np.exp(-2*L),zz,4*np.exp(-2*L),zz,zz]); sn=J([s,zz,c,zz,zz,-s])
    ci2=J([1/c**2,zz,2*s/c**3,zz,zz,2/c**2+6*s*s/c**4])
    T,A,B,F,S,At=[J(x) for x in f]
    g,h,z=metric(T,A,B,F,S,e,sn,ci2); G,d=chris(g,h,z)
    one=J([o,zz,zz,zz,zz,zz]); zj=J([zz]*6)
    g0,h0,z0=metric(one,one,one,zj,one,e,sn,ci2); G0,_=chris(g0,h0,z0)
    xi=[z]*4
    for a in (1,2):
        x=z
        for b in range(4):
            for k in range(4):
                if b!=k and not(b in(1,2) and k in(1,2)): continue
                x=x+h[b][k]*(G[a][b][k]-G0[a][b][k])
        xi[a]=x
    xl=[z]*4
    for a in (1,2): xl[a]=g[a][1]*xi[1]+g[a][2]*xi[2]
    Fd=[z]*4; Fd[1]=At.dl(); Fd[2]=At.dt()  # F_{at}=d_a At
    FF=0; 
    for a in(1,2):
        for b in(1,2): FF=FF+h[a][b].d[0]*Fd[a].d[0]*Fd[b].d[0]
    E2=FF*h[0][0].d[0]   # F_{at}F_b^t g^{ab}= negative
    F2=2*E2
    tr=[z]*4
    for b in range(4):
        for a in range(4): tr[b]=tr[b]+G[a][a][b]
    out=[]
    for (b,k) in [(0,0),(1,1),(2,2),(1,2),(3,3)]:
        R=0*o
        for a in range(4): R=R+d(a,G[a][b][k]).d[0]+tr[a].d[0]*G[a][b][k].d[0]
        R=R-0.5*(d(k,tr[b]).d[0]+d(b,tr[k]).d[0])
        for a in range(4):
            for m in range(4): R=R-G[a][k][m].d[0]*G[m][a][b].d[0]
        dx=0.5*(d(b,xl[k]).d[0]+d(k,xl[b]).d[0])
        for a in(1,2): dx=dx-G[a][b][k].d[0]*xl[a].d[0]
        if b==0: TT=FF
        elif b==3: TT=0
        else: TT=h[0][0].d[0]*Fd[b].d[0]*Fd[k].d[0]
        out.append(R+3*g[b][k].d[0]-dx-2*(TT-0.25*g[b][k].d[0]*F2))
    M=0
    ff=[z]*4
    for a in(1,2): ff[a]=(h[a][1]*Fd[1]+h[a][2]*Fd[2])*h[0][0]
    for a in(1,2): M=M+d(a,ff[a]).d[0]+tr[a].d[0]*ff[a].d[0]
    c2=c*c
    out=[out[0]*c2*np.exp(2*L),out[1]*c2,out[2]*c2,out[3]*c2/s,out[4]*c2/s**2, M/c2*np.exp(-2*L)]
    x2=xl[1].d[0]*xi[1].d[0]+xl[2].d[0]*xi[2].d[0]
    return out,x2
class Grid:
    def __init__(s,Nx,Nt,Lam):
        s.X,D,_=cheb(Nx,0,1); s.Lam=Lam
        n=2*Nt+1; y,Dy,_=cheb(n,-1,1); ka=float(os.environ.get('KA','2.5')); th=np.pi/2*np.sinh(ka*y)/np.sinh(ka); th[0]=-np.pi/2; th[-1]=np.pi/2; Dt=Dy/(np.pi/2*ka*np.cosh(ka*y)/np.sinh(ka))[:,None]; s.y=y
        i=np.arange(Nt+1); hi=n-i  # hi: theta from pi/2 down
        s.th=th[hi]; s.yh=y[hi]; s.D1t=Dt[np.ix_(hi,hi)]+Dt[np.ix_(hi,i)]; D2=Dt@Dt; s.D2t=D2[np.ix_(hi,hi)]+D2[np.ix_(hi,i)]
        X=s.X; s.nx,s.nt=Nx+1,Nt+1
        # d/dl = X(1-X) d/dX
        s.D1x=(X*(1-X))[:,None]*D; s.D2x=s.D1x@s.D1x; s.DX=D
        s.XX,s.TT=np.meshgrid(X,s.th,indexing='ij')
        Ix,It=np.eye(s.nx),np.eye(s.nt)
        s.ops=[np.kron(Ix,It),np.kron(s.D1x,It),np.kron(Ix,s.D1t),np.kron(s.D2x,It),np.kron(s.D1x,s.D1t),np.kron(Ix,s.D2t)]
        s.inn=((s.XX>1e-12)&(s.XX<1-1e-12)&(s.TT<np.pi/2-1e-12)).ravel()
        with np.errstate(divide='ignore'): s.rho=Lam*s.XX/(1-s.XX)
    def jets(s,u): return [[ (x.reshape(-1))[s.inn] for x in (v,s.D1x@v,v@s.D1t.T,s.D2x@v,s.D1x@v@s.D1t.T,v@s.D2t.T)] for v in u]
def solve(G,a,mu,u0,tol=1e-10,verb=True,maxit=12):
    n=G.nx*G.nt; inn=G.inn; idx=np.where(inn)[0]; m=len(idx)
    u=u0.copy(); r=G.rho; 
    bt=np.isclose(G.TT,np.pi/2)
    fin=np.where(np.isfinite(r),r,0)
    muv=np.where(np.isfinite(r),a*mu(fin),0.)
    for k,v in enumerate([1,1,1,0,1]): 
        u[k][(~inn).reshape(G.nx,G.nt)]=v
    ba=np.where(G.XX<1e-12,a*mu(0.),np.where(G.XX>1-1e-12,0.,muv))
    u[5][(~inn).reshape(G.nx,G.nt)]=ba[(~inn).reshape(G.nx,G.nt)]
    L=np.log(r.ravel()[inn]); TH=G.TT.ravel()[inn]
    ops=[o[np.ix_(idx,idx)] for o in G.ops]
    for it in range(maxit):
        f=G.jets(u); R,x2=resid(f,L,TH); R0=np.concatenate(R)
        J_=np.zeros((6*m,6*m)); h=1e-30
        for k in range(6):
            for j in range(6):
                fc=[list(x) for x in f]; fc[k][j]=f[k][j]+1j*h
                Rj,_=resid(fc,L,TH)
                for e in range(6):
                    p=np.imag(Rj[e])/h
                    if np.any(p): J_[e*m:(e+1)*m,k*m:(k+1)*m]+=p[:,None]*ops[j]
        rs=np.abs(J_).max(1); 
        dx=sl.lu_solve(sl.lu_factor(J_/rs[:,None],overwrite_a=True,check_finite=False),-R0/rs)
        for k in range(6): 
            w=u[k].ravel(); w[inn]+=dx[k*m:(k+1)*m]; u[k]=w.reshape(G.nx,G.nt)
        s=np.abs(dx).max()
        if verb: print('  it',it,'res',np.abs(R0/rs).max(),'step',s,flush=True)
        if s<tol or not np.isfinite(s) or s>50: break
    f=G.jets(u); R,x2=resid(f,L,TH)
    return u,np.sqrt(np.abs(x2)).max(),s
def axis(G,u):
    # theta=0 values by even barycentric interpolation, return X-dense curve of P, also derivs
    th=np.concatenate([G.yh,-G.yh]); n=len(th); 
    o=np.argsort(th); w=np.ones(n); w[0]=w[-1]=.5; w*=(-1.)**np.arange(n); ww=np.empty(n); ww[o]=w
    def ev(v,t):
        q=ww/(t-th); return (np.concatenate([v,v],1)@q)/q.sum()
    return ev
