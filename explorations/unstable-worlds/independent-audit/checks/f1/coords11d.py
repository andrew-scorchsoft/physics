"""F1 check. Full NONLINEAR 11D equations in local coordinates, no linearised formula used anywhere.
  E_MN = R_MN - a F_MPQR F_N^PQR + b g_MN F^2 ,  J = d_M(sqrt(-g) F^MNPQ) + k (1/2)(F^F)~      (a=1/12, b=1/144, |k|=1)
AdS5 in Poincare coordinates with phi=z^Delta (x = m^2L^2 = Delta(Delta-4)); G/H near the origin with g=exp(y.T).
Metric and flux are Taylor-expanded to second order at one point ('jets'); the derivative in the perturbation is taken
by a contour sum over complex eps.  One component v of the irrep per run, all 8 v's give all equations.
Written from the action only; imports nothing from the other agents."""
import numpy as np, itertools as it
from scipy.linalg import null_space, svd, eig
from scipy.optimize import least_squares
NV=7                       # variables: z, y1..y6   (nothing depends on x^mu)
pos=[0,5,6,7,8,9,10]       # their places among the 11 coordinates (z,x1..x4,y1..y6)
class J:                   # second-order jet
    def __init__(s,v,d=None,dd=None):
        s.v=np.asarray(v,complex); s.d=np.zeros(s.v.shape+(NV,),complex) if d is None else d
        s.dd=np.zeros(s.v.shape+(NV,NV),complex) if dd is None else dd
    def __add__(a,b): return J(a.v+b.v,a.d+b.d,a.dd+b.dd)
    def __rmul__(a,c): return J(c*a.v,c*a.d,c*a.dd)
def ein(sub,a,b):
    i,o=sub.split('->'); p,q=i.split(',')
    f=lambda x,y,X,Y,O: np.einsum(f'{p}{X},{q}{Y}->{o}{O}',x,y,optimize=True)
    t=f(a.d,b.d,'Y','Z','YZ')
    return J(f(a.v,b.v,'','',''), f(a.d,b.v,'Y','','Y')+f(a.v,b.d,'','Y','Y'),
             f(a.dd,b.v,'YZ','','YZ')+f(a.v,b.dd,'','YZ','YZ')+t+np.swapaxes(t,-1,-2))
def zpow(p):
    d=np.zeros(NV,complex); d[0]=p; dd=np.zeros((NV,NV),complex); dd[0,0]=p*(p-1); return J(1.,d,dd)
# ---- 8-form wedge table
trip=list(it.combinations(range(11),3)); 
def sgn(p):
    s=1;p=list(p)
    for i in range(len(p)):
        while p[i]!=i: j=p[i]; p[i],p[j]=p[j],p[i]; s=-s
    return s
W=[]
for r,t in enumerate(trip):
    rest=[i for i in range(11) if i not in t]
    for A in it.combinations(rest,4):
        B=[i for i in rest if i not in A]; W.append((r,A,tuple(B),sgn(list(t)+list(A)+B)))
Wr=np.array([w[0] for w in W]);WA=np.array([w[1] for w in W]).T;WB=np.array([w[2] for w in W]).T;Ws=np.array([w[3] for w in W])
T3=np.array(trip).T
def residual(g,F,a=1/12,b=1/144,k=1.):
    """g: jet (11,11); F: jet (11^4) with first derivatives. returns E_MN (66) and J^NPQ (165)."""
    gi=np.linalg.inv(g.v); dg=np.zeros((11,11,11),complex); dg[:,:,pos]=g.d
    ddg=np.zeros((11,)*4,complex); ddg[np.ix_(range(11),range(11),pos,pos)]=g.dd
    Gl=.5*(np.einsum('mab->mab',np.einsum('mab->mab',dg))+np.einsum('mba->mab',dg)-np.einsum('abm->mab',dg)) # Gamma_{m,ab}
    dGl=.5*(np.einsum('mabc->mabc',ddg)+np.einsum('mbac->mabc',ddg)-np.einsum('abmc->mabc',ddg))
    G=np.einsum('nm,mab->nab',gi,Gl); dgi=-np.einsum('na,abc,bm->nmc',gi,dg,gi,optimize=True)
    dG=np.einsum('nmc,mab->nabc',dgi,Gl)+np.einsum('nm,mabc->nabc',gi,dGl)
    R=np.einsum('nabn->ab',dG)-np.einsum('nanb->ab',dG)+np.einsum('nnm,mab->ab',G,G)-np.einsum('nbm,man->ab',G,G)
    f=F.v; dF=np.zeros((11,)*5,complex); dF[...,pos]=F.d
    u=lambda X:np.einsum('ai,bj,ck,dl,ijkl->abcd',gi,gi,gi,gi,X,optimize=True)
    fu=u(f); FF=np.einsum('mpqr,npqr->mn',f,np.einsum('npqr,nm->mpqr',fu,g.v)); F2=np.einsum('mm,m->',np.einsum('mn,nk->mk',FF,gi),np.ones(11))
    E=R-a*FF+b*g.v*F2
    sq=np.sqrt(-np.linalg.det(g.v)); dls=.5*np.einsum('ab,abc->c',gi,dg)
    div=np.einsum('m,mnpq->npq',dls,fu)+np.einsum('mim,ijkl,nj,pk,ql->npq',dgi,f,gi,gi,gi,optimize=True)\
       +np.einsum('mi,njm,ijkl,pk,ql->npq',gi,dgi,f,gi,gi,optimize=True)+np.einsum('mi,nj,pkm,ijkl,ql->npq',gi,gi,dgi,f,gi,optimize=True)\
       +np.einsum('mi,nj,pk,qlm,ijkl->npq',gi,gi,gi,dgi,f,optimize=True)+np.einsum('mi,nj,pk,ql,ijklm->npq',gi,gi,gi,gi,dF,optimize=True)
    cs=np.zeros(165,complex); np.add.at(cs,Wr,Ws*f[tuple(WA)]*f[tuple(WB)])
    iu=np.triu_indices(11)
    return np.concatenate([E[iu],sq*div[tuple(T3)]+.5*k*cs])
# ---- group data
def su3():
    l=np.zeros((8,3,3),complex); s=[(0,1),(0,2),(1,2)]
    for n,(i,j) in enumerate([(0,1),(1,2),(2,0)]):      # cyclic root planes
        l[2*n][i,j]=l[2*n][j,i]=1; l[2*n+1][i,j]=-1j; l[2*n+1][j,i]=1j
    l[6]=np.diag([1,-1,0]); l[7]=np.diag([1,1,-2])/3**.5
    return -.5j*l
def struct(T):
    n=len(T); f=np.zeros((n,n,n))
    for a in range(n):
        for b in range(n):
            c=T[a]@T[b]-T[b]@T[a]; f[a,b]=np.real([-2*np.trace(c@t) for t in T])
    return f                                            # [Ta,Tb]=f[a,b,c]Tc
def asym(x,n):
    o=0
    for p in it.permutations(range(n)): o=o+sgn(p)*np.transpose(x,p+tuple(range(n,x.ndim)))
    return o
class Space:
    """m = list of generators of g tangent to M (None = flat torus direction), h = isotropy generators."""
    def __init__(s,f,m,h):
        s.f=f;s.m=m;s.h=h;N=len(f); g8=np.eye(N)
        ad=np.einsum('abc->acb',f)                      # (ad_a)^c_b = f[a,b,c]
        # e = m-part of g^-1dg = dY - 1/2[Y,dY] + 1/6[Y,[Y,dY]]
        idx=[i for i,q in enumerate(m) if q is not None]
        A=np.zeros((N,N,NV)); 
        for i in idx: A[:,:,1+i]=ad[m[i]]
        AA=np.einsum('abY,bcZ->acYZ',A,A); AA=AA+np.swapaxes(AA,-1,-2)
        s.Adinv=J(np.eye(N),-A.astype(complex),(.5*AA).astype(complex))
        full=J(np.eye(N),-.5*A.astype(complex),(AA/6).astype(complex))
        e=J(np.eye(6)); 
        for i in idx:
            for j in idx:
                e.v[i,j]=full.v[m[i],m[j]];e.d[i,j]=full.d[m[i],m[j]];e.dd[i,j]=full.dd[m[i],m[j]]
        s.e=e                                           # e^a_m
        s.iso=[np.array([[ad[q][m[i],m[j]] if (m[i] is not None and m[j] is not None) else 0 for j in range(6)] for i in range(6)]) for q in h]
        s.ad8=[ad[q] for q in h]
    def inv(s,rank,sym,rep=True):
        """H-invariant tensors of given type, tensored with the adjoint if rep"""
        if sym: B=[]; 
        base=[]
        for c in (it.combinations_with_replacement(range(6),2) if sym else it.combinations(range(6),rank)):
            t=np.zeros((6,)*rank)
            for p in set(it.permutations(c)): t[p]=1 if sym else sgn(np.argsort(np.argsort(p)))
            if rank==0:t=np.array(1.)
            base.append(t)
        n=8 if rep else 1; M=[]
        E=[np.multiply.outer(t,np.eye(n)[k]) for t in base for k in range(n)]
        for q,r in zip(s.iso,s.ad8):
            col=[]
            for x in E:
                y=0
                for ax in range(rank): y=y+np.moveaxis(np.tensordot(q,x,axes=(1,ax)),0,ax)
                if rep: y=y+np.moveaxis(np.tensordot(r,x,axes=(1,rank)),0,rank)
                col.append(np.ravel(y+0*x))
            M.append(np.array(col).T)
        ns=null_space(np.concatenate(M),rcond=1e-10); 
        X=[sum(c*x for c,x in zip(v,E)) for v in ns.T]
        return X if rep else [x[...,0] for x in X]
def embed(t,ax):            # put a jet with internal indices into 11 dims
    n=len(ax); r=np.ix_(*[a for a in ax])
    o=J(np.zeros((11,)*n)); o.v[r]=t.v; o.d[r]=t.d; o.dd[r]=t.dd; return o
I6=list(range(5,11))
def low(sp,t):              # frame -> coordinate
    n=t.v.ndim; L='abcdef'
    for i in range(n):
        s=L[:n]; t=ein(f'{s},{s[i]}x->{s[:i]}x{s[i+1:]}',t,sp.e)
    return t
def dform(C):               # exterior derivative as a jet with value and first derivative
    n=C.v.ndim; X=np.zeros((11,)+C.v.shape,complex); X[pos]=np.moveaxis(C.d,-1,0)
    Y=np.zeros((11,)+C.v.shape+(NV,),complex); Y[pos]=np.moveaxis(C.dd,-2,0)
    def al(Z):
        o=Z.copy()
        for i in range(1,n+1): o=o-np.swapaxes(Z,0,i)
        return o
    # C antisymmetric: (dC)_{m n..}=d_m C_n.. - (swap m with each)
    return J(al(X),al(Y))
def background(sp,met,L,Gf):
    t=low(sp,J(met)); g=embed(t,[I6]*2); zz=zpow(-2)
    for i,s in enumerate([1,-1,1,1,1]):
        g.v[i,i]=s*L*L*zz.v; g.d[i,i]=s*L*L*zz.d; g.dd[i,i]=s*L*L*zz.dd
    return g,embed(low(sp,J(Gf)),[I6]*4)
def modes(sp):
    return dict(h=sp.inv(2,True),c=sp.inv(3,False),V=sp.inv(1,False),b=sp.inv(2,False),Y=sp.inv(0,False))
def matrix(sp,bg,md,L,Del,fixed=True,**kw):
    """Residual matrix. fixed: h_mn(12), c(16), h_munu = s g_munu (2).  Otherwise add h_{mu a}, c_{mu ab}, nabla nabla."""
    g0,F0=bg; ph=zpow(Del); dph=Del*zpow(Del-1); cols=[]
    def harm(t,v):
        n=t.ndim-1; s='abcde'[:n]
        w=ein('AB,B->A',sp.Adinv,J(v)); return low(sp,ein(f'{s}A,A->{s}',J(t),w))
    def z0(): return J(np.zeros((11,11))),J(np.zeros((11,)*3))
    gens=[]
    for t in md['h']:
        def q(v,t=t): a,b=z0(); return embed(ein('ab,->ab',harm(t,v),ph),[I6]*2),b
        gens.append(q)
    for t in md['c']:
        def q(v,t=t): a,b=z0(); return a,embed(ein('abc,->abc',harm(t,v),ph),[I6]*3)
        gens.append(q)
    def diag(t,v,fz,fx):
        a,b=z0(); Y=harm(t,v)
        for i,s in enumerate([1,-1,1,1,1]):
            w=ein(',->',Y,fz if i==0 else s*fx); a.v[i,i]=w.v;a.d[i,i]=w.d;a.dd[i,i]=w.dd
        return a,b
    for t in md['Y']: gens.append(lambda v,t=t: diag(t,v,zpow(Del-2),zpow(Del-2)))
    if not fixed:
        for t in md['Y']: gens.append(lambda v,t=t: diag(t,v,Del**2*zpow(Del-2),-Del*zpow(Del-2)))
        for t in md['V']:
            def q(v,t=t):
                a,b=z0(); w=ein('a,->a',harm(t,v),dph)
                for (i,j) in ((0,I6),(I6,0)): a.v[i,j]=w.v;a.d[i,j]=w.d;a.dd[i,j]=w.dd
                return a,b
            gens.append(q)
        for t in md['b']:
            def q(v,t=t):
                a,b=z0(); w=ein('ab,->ab',harm(t,v),dph)
                for A,x in ((np.ix_([0],I6,I6),lambda y:y[None]),(np.ix_(I6,[0],I6),lambda y:-y[:,None]),(np.ix_(I6,I6,[0]),lambda y:np.moveaxis(y[None],0,2))):
                    b.v[A]=x(w.v);b.d[A]=x(w.d);b.dd[A]=x(w.dd)
                return a,b
            gens.append(q)
    n=4;r=.002
    for q in gens:
        col=[]
        for v in np.eye(8):
            dg,c=q(v); dF=dform(c); s=0
            for k in range(n):
                e=r*np.exp(2j*np.pi*k/n); s=s+residual(g0+e*dg,F0+e*dF,**kw)*np.exp(-2j*np.pi*k/n)
            col.append(s/(n*r))
        cols.append(np.concatenate(col))
    return np.array(cols).T
def linear(M,Del):
    """row combinations that depend on x only: split zz,xx into g_munu and nabla nabla parts; divide mu-type rows by Delta"""
    N=231; iu=list(zip(*np.triu_indices(11))); X=M.reshape(8,N,-1).copy(); zz,xx=iu.index((0,0)),iu.index((2,2))
    A=(X[:,zz]-X[:,xx])/(Del**2+Del); B=X[:,xx]+Del*A; X[:,zz]=A; X[:,xx]=B
    for i in (1,3,4): X[:,iu.index((i,i))]=0
    for r,(i,j) in enumerate(iu):
        if i==0 and j>=5: X[:,r]/=Del
    for r,t in enumerate(trip):
        if t[0]==0 and t[1]>=5: X[:,66+r]/=Del
    return X.reshape(8*N,-1)
def spectrum(sp,bg,md,L,tol=1e-7,**kw):
    f=lambda x: linear(matrix(sp,bg,md,L,2+(4+x+0j)**.5,**kw),2+(4+x+0j)**.5)
    P,Q,T=f(1.),f(3.),f(-7.); R1=(Q-P)/2;R0=P-R1; lin=abs(R0-7*R1-T).max()
    R=np.linalg.qr(np.hstack([R0,R1]),mode='r'); n=R0.shape[1]; R0,R1=R[:,:n],R[:,n:]
    rng=np.random.default_rng(3); z=rng.normal(size=(n,R.shape[0])); w=eig(z@R0,-z@R1,right=False)
    out=[]
    for x in w:
        if np.isfinite(x) and abs(x)<1e4:
            s=svd(R0+x*R1,compute_uv=0); 
            if s[-1]<tol*s[0]: out.append(x)
    out=np.array(sorted(out,key=lambda q:q.real)); return out,lin
