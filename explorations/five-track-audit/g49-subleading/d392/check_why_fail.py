"""Checks for WHY-FAIL.md.  Everything is computed here; only the kinematic map maps() is copied from d391/check_vertex2.py.
NUMERICAL checks, not proofs.  The values wanted were known beforehand (see the report).
Engine: : every holomorphic operator is one exponential on the lattice (H1..H5; phi; chi; sigma), signature (+5,-,+,+),
with one 2-cocycle for all signs.  xi=e^chi, eta~e^-chi, c=e^sigma, b~e^-sigma.  dX by Wick.  Disc = doubled plane, psi~ -> -psi, S~ -> -i S."""
import time; T00=time.time()
import math, scipy.linalg as sl
import numpy as np, itertools, functools
G=np.diag([1,1,1,1,1,-1,1,1.])
B=np.zeros((8,8)); B[0,:6]=[.5]*5+[-.5]
for i in range(4): B[1+i,i+1]=1; B[1+i,i+2]=-1
B[5,4]=1; B[5,5]=1; B[6,6]=1; B[7,7]=1
Bi=np.linalg.inv(B); gr=np.rint(B@G@B.T).astype(int); nn=np.diag(gr); Mc=np.tril((gr+np.outer(nn,nn))%2,-1)
@functools.lru_cache(None)
def _ipe(v,w):
    v=np.array(v);w=np.array(w); m=np.rint(v@Bi).astype(int); n=np.rint(w@Bi).astype(int)
    assert abs(m@B-v).max()+abs(n@B-w).max()<1e-9,(v,w)
    return int(round(v@G@w)),(-1)**int(m@Mc@n%2)
def ip(v,w): return _ipe(tuple(v),tuple(w))[0]
def eps(v,w): return _ipe(tuple(v),tuple(w))[1]
def vec(a=None,s=0,q=0,x=0,g=0):
    v=np.zeros(8); 
    if a is not None: v[a]=s
    v[5]=q;v[6]=x;v[7]=g; return v
r2=np.sqrt(2)
# operator term: (coef, vec, D covector or None, X polarisation or None)
bv=vec(g=-1); cv=vec(g=1)
bsg=eps(bv,cv)            # b = bsg e^-sigma so that b(z)c(0)=1/z
xv=vec(x=1); hv=vec(x=-1); hsg=eps(hv,xv)   # eta(z)xi(0)=1/z
# c e^-phi psi^(a,s): symmetric two-point sign
tE={}
for a in range(5):
    tE[a,1]=1.; tE[a,-1]=float(eps(vec(a,1,-1,0,1),vec(a,-1,-1,0,1))*1)
# e^phi psi^(a,s) (even, no c): F^(a,s)(z) E^(a,-s)(0) -> + c, same for all
tF={(a,s): tE[a,-s]*eps(vec(a,s,1),vec(a,-s,-1,0,1)) for a in range(5) for s in(1,-1)}
def comp(v):  # v.psi in components psi^(a,+)=(psi1+i psi2)/r2
    v=np.asarray(v,complex); return [(a,s,(v[2*a]-1j*s*v[2*a+1])/r2) for a in range(5) for s in(1,-1) if abs(v[2*a]-1j*s*v[2*a+1])>1e-13]
def E(pol,k=1.): return [(k*c*tE[a,s],vec(a,s,-1,0,1),None,None) for a,s,c in comp(pol)]
SP=[np.array(c)*.5 for c in itertools.product([1,-1],repeat=5) if np.prod(c)==1]
def S(pol,k=1.,gh=1): return [(k*pol[i],np.concatenate([v,[-.5,0,gh]]),None,None) for i,v in enumerate(SP) if abs(pol[i])>1e-13]
Y_=lambda k=1.: [(k,vec(q=-2,x=1,g=1),vec(x=1),None)]      # c dxi e^-2phi
H_=lambda k=1.: [(k,vec(x=-1,g=1),None,None)]                # c eta
K_=lambda k=1.: [(k,vec(q=-2,x=1,g=2),vec(x=1),None)]      # c dc dxi e^-2phi
gF,g3=1j*r2,-1.                                                   # fixed by closure below
ub=[]                                                         # unit vectors for psi.dX
def XX(part='all'):
    o=[]
    if part in('all','c'): o.append((1.,vec(x=1,g=1),vec(x=1),None))
    if part in('all','F'):
        for a in range(5):
            for s in(1,-1):
                e=np.zeros(10,complex); e[2*a]=1/r2; e[2*a+1]=-1j*s/r2    # psi.dX = sum psi^(a,s) dX^(a,-s)
                o.append((gF*tF[a,s],vec(a,s,1),None,e))
    if part in('all','b'):
        v=vec(q=2,x=-1,g=-1); d=v.copy(); d[6]+=-1; o.append((g3,v,d,None))
    return o
def xi_(): return [(1.,vec(x=1),None,None)]
def bact(op,k=1.):   # contour of b around the operator, b immediately to its left
    o=[]
    for c,v,d,X in op:
        assert v[7]==1; w=v.copy(); w[7]=0
        o.append((k*c*bsg*eps(bv,v),w,d,X))
    return o
def cact(op,k=1.):
    return [(k*c*eps(cv,v),v+cv,d,X) for c,v,d,X in op]
TGT=vec(q=-2,x=0,g=3)     # small Hilbert space with xi zero mode as explicit operator in slot 0
class Tab:
    """correlator of slots (alternatives lists).  xi0 zero mode: a spectator xi placed at the far left at 'infinity' (weight 0)"""
    def __init__(s,alts,pairs=None):
        # alts: list of full slot-lists (sum of products)
        g={}
        for slots in alts:
            n=len(slots)
            rem=[None]*n
            def rec(i,c,ch,tot):
                if i==n:
                    if np.abs(tot-TGT).max()<1e-9: s.add(g,c,ch)
                    return
                for t in slots[i]: rec(i+1,c*t[0],ch+[t],tot+t[1])
            # prune by meet in the middle on last slot
            last={}
            for t in slots[-1]: last.setdefault(tuple(t[1]),[]).append(t)
            def rec2(i,c,ch,tot):
                if i==n-1:
                    for t in last.get(tuple(np.round(TGT-tot,6)+0.),()): s.add(g,c*t[0],ch+[t])
                    return
                for t in slots[i]: rec2(i+1,c*t[0],ch+[t],tot+t[1])
            last={tuple(np.round(np.array(k),6)+0.):v for k,v in last.items()}
            rec2(0,1.,[],np.zeros(8))
        s.g=g
    def add(s,g,c,ch):
        n=len(ch); sg=eps(xv,sum(t[1] for t in ch)); e=[]
        for i in range(n):
            for j in range(i+1,n): p,q=_ipe(tuple(ch[i][1]),tuple(ch[j][1])); sg*=q; e.append(p)
        key=(tuple(e),tuple(None if t[2] is None else tuple(t[2]) for t in ch),tuple(tuple(t[1]) if any(u[2] is not None for u in ch) else None for t in ch),
             tuple(None if t[3] is None else tuple(t[3]) for t in ch))
        g[key]=g.get(key,0)+c*sg
    def ev(s,z,mom=()):
        """z list of arrays; mom = [(p,zi,zbi)]; KN factor not included"""
        n=len(z); out=0; z=[np.asarray(w,complex) for w in z]; cache={}
        sh=np.broadcast(*z).shape; out=np.zeros(sh,complex)
        pr=[(i,j) for i in range(n) for j in range(i+1,n)]
        def pw(i,j,p):
            if (i,j,p) not in cache: cache[i,j,p]=(z[i]-z[j])**p
            return cache[i,j,p]
        Xc={}
        for (e,D,V,X),c in s.g.items():
            if abs(c)<1e-14: continue
            t=c
            Dl=[i for i in range(n) if D[i] is not None]
            if Dl:
                A=[sum((np.array(D[i])@G@np.array(V[j]))/(z[i]-z[j]) for j in range(n) if j!=i and abs(np.array(D[i])@G@np.array(V[j]))>1e-12) for i in Dl]
                def wd(l):
                    if not l: return 1.
                    i=l[0]; r=A[i]*wd(l[1:])
                    for j in l[1:]:
                        k=np.array(D[Dl[i]])@G@np.array(D[Dl[j]])
                        if k: r=r+k/(z[Dl[i]]-z[Dl[j]])**2*wd([m for m in l[1:] if m!=j])
                    return r
                t=t*wd(list(range(len(Dl))))
            Xl=[i for i in range(n) if X[i] is not None]
            if Xl:
                key=tuple((i,X[i]) for i in Xl)
                if key not in Xc:
                    def one(i): 
                        u=np.array(X[i]); return sum(-.5j*(u@p)*(1/(z[i]-a)-1/(z[i]-b)) for p,a,b in mom)
                    def wx(l):
                        if not l: return 1.
                        i=l[0]; r=one(i)*wx(l[1:])
                        for j in l[1:]:
                            k=np.array(X[i])@np.array(X[j])
                            if abs(k)>1e-13: r=r-.5*k/(z[i]-z[j])**2*wx([m for m in l[1:] if m!=j])
                        return r
                    Xc[key]=wx(Xl)
                t=t*Xc[key]
            if np.ndim(t)==0 and t==0: continue
            for (i,j),p in zip(pr,e):
                if p: t=t*pw(i,j,p)
            out=out+t
        return out
def dual(p): return np.asarray(p)
I16=np.eye(16); E10=np.eye(10)
# gamma matrices: E^m(z) S^a S^b ; normalise by Clifford
gup=np.zeros((10,16,16),complex)
for m in range(10):
    for a in range(16):
        for b in range(16):
            sl=[E(E10[m]),S(I16[a]),S(I16[b])]
            T=Tab([sl]); 
            if T.g: gup[m,a,b]=T.ev([.3,1.1,2.7])
def vp(a): v=np.zeros(10,complex); v[2*a-2]=1/r2; v[2*a-1]=1j/r2; return v
def vm(a): return vp(a).conj()
def dot(a,b): return np.sum(a*b)
def kin(s,a=.6,b=.4,c=.3,d=.8):
    p=vp(1); k=s*vm(1)+vp(2); lp=vm(1)+a*vm(2)+b*vp(3); lk=vm(2)+c*vp(4)+d*vm(1)
    assert abs(dot(p,p))+abs(dot(k,k))+abs(dot(lp,lp))+abs(dot(lk,lk))+abs(dot(lp,p)-1)+abs(dot(lk,k)-1)<1e-12
    return p,k,lp,lk
IS=1/np.sqrt(8)
def VD(p,l=None,f=1.):
    """(-1,-1) dilaton at (z,zb): list of [op(z),op(zb)].  l given: l vertex, e=(eta-lp-pl)/sqrt8.  l None: (A.27)/sqrt8"""
    o=[[E(vp(a),f*IS),E(vm(a),-1.)] for a in range(1,6)]+[[E(vm(a),f*IS),E(vp(a),-1.)] for a in range(1,6)]
    if l is None: o+=[[Y_(f*IS),H_()],[H_(-f*IS),Y_()]]
    else: o+=[[E(-l,f*IS),E(p,-1.)],[E(-p,f*IS),E(l,-1.)]]
    return o
def BV(V,vz,vzb):
    """b contour moving the closed string (velocities vz, vzb); b stands left of the pair"""
    return [[bact(a,vz),b] for a,b in V]+[[[((-1)**ip(v,v)*c,v,d,X) for c,v,d,X in a],bact(b,vzb)] for a,b in V]
def ring(z,r,N,ph=.37): return z+r*np.exp(2j*np.pi*(np.arange(N)+ph)/N)
def cay(side,rho,N,y=1.,ph=.37):   # equal points on |zeta|=rho, zeta the rotation-symmetric coordinate about side*i*y
    z=rho*np.exp(2j*np.pi*(np.arange(N)+ph)/N); w=1j*y*(1+z)/(1-z); return w if side>0 else -w
def gauss(edges,n):
    x,w=np.polynomial.legendre.leggauss(n); X=[];W=[]
    for a,b in zip(edges[:-1],edges[1:]): X.append((a+b)/2+(b-a)/2*x); W.append(w*(b-a)/2)
    return np.concatenate(X),np.concatenate(W)
def ygrid(y0,n=12,pan=None,s=3.):
    """log grid from y0 to 1/2, then 1-y=u^2-type grid to 1"""
    pan=pan or max(2,int(np.log(.5/y0)/1.2)); t,w=gauss(np.linspace(np.log(y0),np.log(.5),pan+1),n); Y=[np.exp(t)];W=[w*np.exp(t)]
    t,w=gauss([0,.25,.5**.5],n); Y.append(1-t*t);W.append(2*t*w); return np.concatenate(Y),np.concatenate(W)
def I8(s,y0): 
    y,w=ygrid(y0,24); return 8*s*np.sum(w*(1+y*y)*(1-y)**(s-1)/(y*(1+y)**(s+1)))
PP2=[('F','F'),('c','b'),('b','c')]
def par(t): return (-1)**ip(t[1],t[1])
class BT:
    """B_y on the cluster [X(b)] V(k;iy): dilation field v(w)=w/y about 0, acting on every c in the cluster (X's c included).
    pre: list of alternatives of slot lists standing before; each slot list is [..]; cluster slots: optional X then the two closed-string ops.
    Evaluates the sum of tables with the factor position/y."""
    def __init__(s,pre,V,xb=True,Pa=('F','c','b'),sets=None):
        """pre: list of (tag, slots, pos-count); xb: PCO on cluster"""
        s.t=[]
        for tag,slots in pre:
            want={'F':'F','c':'b','b':'c',None:None}[tag] if xb else None
            for a,b in V:
                cl=([XX(want)] if want else [])+[a,b]
                n0=len(slots)
                for j in range(len(cl)):
                    if not any(t[1][7]>=1 for t in cl[j]): continue
                    sl=[list(x) for x in cl]
                    for i in range(j): sl[i]=[(par(t)*t[0],)+t[1:] for t in sl[i]]
                    sl[j]=bactm(sl[j]); s.t.append((n0+j,slots+sl))
        g={}
        for i,sl in s.t: g.setdefault(i,[]).append(sl)
        s.T={i:Tab(v) for i,v in g.items()}
    def ev(s,z,mom,y): return sum(T.ev(z,mom)*z[i]/y for i,T in s.T.items() if T.g)
def bactm(op):
    """b_{-1} on single exponentials with one c (residue of b(z')O(z))"""
    o=[]
    for c,v,d,X in op:
        assert v[7]==1 and (d is None or d[7]==0); w=v.copy(); w[7]=0
        o.append((c*bsg*eps(bv,v),w,d,X))
    return o

# ---- theta sector
import scipy.linalg as sl
gU=gup*r2; gL=np.array([np.linalg.inv(gU[m]) for m in range(10)])
up=lambda v:np.einsum('m,mab->ab',v,gU); lo=lambda v:np.einsum('m,mab->ab',v,gL)
def nullb(k):
    M=sl.null_space(lo(k)).T.copy(); r=0
    for c in range(16):
        if r>=8: break
        pv=r+np.argmax(abs(M[r:,c]))
        if abs(M[pv,c])<1e-9: continue
        M[[r,pv]]=M[[pv,r]]; M[r]/=M[r,c]
        for j in range(8):
            if j!=r: M[j]-=M[j,c]*M[r]
        r+=1
    M[abs(M)<1e-12]=0; return M
def upol(k,lk,lam): # u[mu,a]
    return np.array([gL[m]@lam-k[m]*(lo(lk)@lam) for m in range(10)])
def LAM(u,kind,f=1.):
    o=[]
    for a in range(16):
        if np.abs(u[:,a]).max()>1e-12:
            o.append([E(u[:,a],f),S(I16[a])] if kind=='N' else [S(I16[a],f),E(u[:,a])])
    return o
def th0(i): return bact(S(I16[i]))           # (B_x theta)
def xg(y,lo_=1e-5,hi=1e5,n=7,dp=2.0):
    """log grid both signs; y array -> (Ny,Nx)"""
    t0=np.log(lo_*y); t1=np.log(hi); np_=int(np.max(t1-t0)/dp)+1
    u,w=gauss(np.linspace(0,1,np_+1),n); t=t0[:,None]+(t1-t0)[:,None]*u; x=np.exp(t); wx=x*w*(t1-t0)[:,None]
    return np.concatenate([x,-x],1),np.concatenate([wx,wx],1)
class Theta:
    def __init__(s,sv,ith,il,free,**kw):
        s.p,s.k,s.lp,s.lk=kin(sv,**kw); s.s=sv; s.lam=nullb(s.k)[il]; s.ith=ith
        s.M=[np.eye(16),up(s.lp)@lo(s.p),up(s.lk)@lo(s.p)]; s.row=np.array([ (m@s.lam)[ith] for m in s.M])
        u=upol(s.k,s.lk,s.lam); s.u=u; s.V=VD(s.p,None if free else s.lp)
    def build(s):
        t=th0(s.ith); s.T={};s.W={}
        for kd in 'NR':
            L=LAM(s.u,kd)
            s.T[kd]=BT([(P,[XX(P),t]+v) for P in 'Fcb' for v in s.V],L)
            s.W[kd]=Tab([[xi_(),XX(P),t]+v+l for P in 'Fcb' for v in s.V for l in L])
        s.C={kd:Tab([[S(I16[s.ith])]+l for l in LAM(s.u,kd)]) for kd in 'NR'}
    def two(s): return {kd:s.C[kd].ev([0.,1j,-1j]).item() for kd in 'NR'}
    def mom(s,y): return [(s.p,1j,-1j),(s.k,1j*y,-1j*y)]
    def bulkx(s,kd,y,sd,N=6,c=.2,side=None,b=None,a=None,nx=8):
        """x-integrated bulk, y array"""
        y=np.asarray(y,float); x,w=xg(y,n=nx); yy=y[:,None,None,None]; sL=(1 if kd=='N' else -1) if side is None else side
        rho=c*((1-y)/(1+y))[:,None]; ph=np.exp(2j*np.pi*(np.arange(N)+.37)/N)
        ca=lambda ss,Y: ss*1j*Y*(1+rho*ph)/(1-rho*ph)
        A=ca(sd,1.)[:,None,:,None] if a is None else a; Bp=ca(sL,y[:,None])[:,None,None,:] if b is None else b
        X=x[:,:,None,None]; f=s.T[kd].ev([A,X,1j,-1j,Bp,1j*yy,-1j*yy],s.mom(yy),yy).mean(axis=(2,3))
        return (f*w).sum(1)*((1-y)/(1+y))**s.s
    def wallx(s,kd,y,sd,bf,xc=None,N=6,c=.2,a=None,nx=8):
        """int dx < xi(b) X(a) theta d Lambda>, |x|>xc; bf='L','0' or number"""
        y=np.asarray(y,float); x,w=xg(y,n=nx)
        if xc is not None:
            t,wt=gauss(np.linspace(np.log(xc),np.log(1e5),16),nx); x=np.exp(t)[None,:]; w=x*wt; x=np.concatenate([x,-x],1); w=np.concatenate([w,w],1)
        yy=y[:,None,None,None]; X=x[:,:,None,None]; ph=np.exp(2j*np.pi*(np.arange(N)+.37)/N); rho=c*((1-y)/(1+y))[:,None]
        ca=lambda ss,Y: ss*1j*Y*(1+rho*ph)/(1-rho*ph)
        A=ca(sd,1.)[:,None,:,None] if a is None else a
        sL=1 if kd=='N' else -1
        if isinstance(bf,str) and bf=='L': b=ca(sL,y[:,None])[:,None,None,:]
        elif isinstance(bf,str) and bf=='-L': b=ca(-sL,y[:,None])[:,None,None,:]
        elif isinstance(bf,str): b=(np.sqrt(np.minimum(abs(x),1)*y[:,None])[:,:,None,None]*np.exp(2j*np.pi*(np.arange(16)+.37)/16))
        else: b=bf
        f=s.W[kd].ev([b,A,X,1j,-1j,1j*yy,-1j*yy],s.mom(yy)).mean(axis=(2,3))
        return (f*w).sum(1)*((1-y)/(1+y))**s.s

# ---- phi sector with an axion partner
def AX(k):  # axion pair, norm fixed later by <phi ax>
    f=-lo(k)/np.sqrt(32); return [[S(I16[a]),S(f[a])] for a in range(16) if np.abs(f[a]).max()>1e-13]
class Phi:
    """<phi_t(x) dil(p;i) ax(k;iy)>, t a polarisation vector"""
    def __init__(s,sv,t,free,**kw):
        s.p,s.k,s.lp,s.lk=kin(sv,**kw); s.s=sv; s.t=t; s.V=VD(s.p,None if free else s.lp); A=AX(s.k)
        ph=bactm(E(t))
        s.T=BT([(P,[XX(P),ph]+v) for P in 'Fcb' for v in s.V],A)
        s.W=Tab([[xi_(),XX(P),ph]+v+l for P in 'Fcb' for v in s.V for l in A])
        s.A2=BT([(None,[XX(P)]+v) for P in 'Fcb' for v in s.V],A,xb=False)
        s.C=Tab([[E(t)]+a for a in A])
    def mom(s,y): return [(s.p,1j,-1j),(s.k,1j*y,-1j*y)]
    def pts(s,y,sd,N,c=.2):
        ph=np.exp(2j*np.pi*(np.arange(N)+.37)/N); rho=c*((1-y)/(1+y))[:,None]
        ca=lambda ss,Y: ss*1j*Y*(1+rho*ph)/(1-rho*ph)
        return ca(sd,1.),ca(1,y[:,None]),ca(-sd,1.)
    def a2(s,Y,W,N=8):
        r=0
        for sd in (1,-1):
            A,_,_=s.pts(Y,sd,N); yy=Y[:,None]
            r=r+(s.A2.ev([A,1j,-1j,1j*yy,-1j*yy],s.mom(yy),yy).mean(1)*((1-Y)/(1+Y))**s.s*W).sum()/2
        return r
    def bulk(s,Y,W,N=4):
        r=0; x,w=xg(Y); yy=Y[:,None,None,None]
        for sd in (1,-1):
            A,Bp,_=s.pts(Y,sd,N)
            f=s.T.ev([A[:,None,:,None],x[:,:,None,None],1j,-1j,Bp[:,None,None,:],1j*yy,-1j*yy],s.mom(yy),yy).mean(axis=(2,3))
            r=r+((f*w).sum(1)*((1-Y)/(1+Y))**s.s*W).sum()/2
        return r
    def wall(s,L,N=8):
        y=np.array([L**-2.]); t,wt=gauss(np.linspace(np.log(1/L),np.log(1e5),16),8); x=np.exp(t); w=x*wt; x=np.concatenate([x,-x])[None,:,None,None]; w=np.concatenate([w,w])
        r=0; yy=y[0]
        for sd in (1,-1):
            A,Bp,Bm=s.pts(y,sd,N)
            g=lambda b:(s.W.ev([b,A[:,None,:,None],x,1j,-1j,1j*yy,-1j*yy],s.mom(yy)).mean(axis=(2,3))[0]*w).sum()
            r=r+(g(Bp[:,None,None,:])-g(Bm[:,None,None,:]))/2*((1-yy)/(1+yy))**s.s
        return r

# ---- axion-dilatino-theta
def axamp(sv,i,j,L,kw,n=10,N=6,kd='N'):
    T=Theta(sv,i,j,0,**kw); La=LAM(T.u,kd); B=BT([(P,[th0(i)]+a) for P in 'Fcb' for a in AX(T.p)],La)
    W=Tab([[xi_(),th0(i)]+a+l for a in AX(T.p) for l in La])
    Y,w=ygrid(L**-2.,n); x,wx=xg(Y); rho=.2*((1-Y)/(1+Y))[:,None]; ph=np.exp(2j*np.pi*(np.arange(N)+.37)/N); b=(1 if kd=='N' else -1)*1j*Y[:,None]*(1+rho*ph)/(1-rho*ph); yy=Y[:,None,None]
    f=B.ev([x[:,:,None],1j,-1j,b[:,None,:],1j*yy,-1j*yy],T.mom(yy),yy).mean(2)
    r=((f*wx).sum(1)*((1-Y)/(1+Y))**T.s*w).sum()
    y=L**-2.; t,wt=gauss(np.linspace(np.log(1/L),np.log(1e5),16),8); x=np.exp(t); wx=np.r_[x*wt,x*wt]; x=np.r_[x,-x][:,None]
    b0=np.sqrt(np.minimum(abs(x),1)*y)*np.exp(2j*np.pi*(np.arange(16)+.37)/16); bL=1j*y*(1+.2*ph)/(1-.2*ph)*(1 if kd=='N' else -1)
    wl=((W.ev([bL[None,:],x,1j,-1j,1j*y,-1j*y],T.mom(y)).mean(1)-W.ev([b0,x,1j,-1j,1j*y,-1j*y],T.mom(y)).mean(1))*wx).sum()*((1-y)/(1+y))**T.s
    return r,wl,T

# ---- Ramond neck, long strip: wall one-form g dL + k du
chi=vec(x=1); 
# operator = list of (coef, [(vec,label,shift)], order of derivative via shift 'd')
def Xb(l):      # b part of X at label l: g3*(d(whole) + extra d eta)
    v=vec(q=2,x=-1,g=-1); e=vec(x=-1); r=v-e
    return [(g3,[(v,l,1)]),(g3*eps(e,r),[(e,l,1),(r,l,0)])]
def Ec(a,s,l,k=1.): return (k*tE[a,s],[(vec(a,s,-1,0,1),l,0)])
def Yc(l,k=1.): r=vec(q=-2,g=1); return (k*eps(r,chi),[(r,l,0),(chi,l,1)])
def Hc(l,k=1.): return (k,[(vec(x=-1,g=1),l,0)])
def Vn(free):
    n=5 if free else 4; o=[]
    for a in range(n):
        for s in(1,-1):
            c,e=Ec(a,s,'z'); d,f=Ec(a,-s,'zb',-1.); o.append((c*d,e+f))
    if free:
        c,e=Yc('z'); d,f=Hc('zb'); o.append((c*d,e+f)); c,e=Hc('z',-1.); d,f=Yc('zb'); o.append((c*d,e+f))
    return o
S_=lambda x:2*np.sin(x/2); C_=lambda x:np.cos(x/2)
def corr(el,pos,cl=None):
    """el: list of (vec,position)"""
    vs=[v for v,_ in el]; zs=[z for _,z in el]; r=1.; n=len(el)
    for i in range(n):
        for j in range(i+1,n):
            p,e=_ip(vs[i],vs[j]); r=r*e
            if p: r=r*S_(zs[i]-zs[j])**p
    for a in range(5):
        t=sum(v[a]*z for v,z in zip(vs,zs))
        r=r*C_(t)
    r=r*S_(-sum(v[7]*z for v,z in zip(vs,zs)))      # theta_1(sum b - sum c)
    t=sum((v[6]+v[5])*z for v,z in zip(vs,zs))
    for v,z in zip(vs,zs):
        if v[6]==1: r=r/C_(t-z)
        if v[6]==-1: r=r*C_(t-z)
    return r
_ip=lambda v,w:_ipe(tuple(v),tuple(w))
def form(u,free,Bs,p,hand,N=12,NB=12,sc=lambda u:1.,A=lambda u:.5/np.tan(u)):
    """<B (xi(mov avg)-xi(p)) X_b(keep avg) V>; B='L' slice mean or 'u' contour"""
    e=np.exp(2j*np.pi*(np.arange(N)+.37)/N); z,zb=u,-u
    dm=min(u,np.pi-u); al=sc(u)
    zeta=lambda r:r*al*e
    c=A(u); W=lambda s0,r:(s0*(u+zeta(r)+c*zeta(r)**2))
    keep=W(1 if hand=='R' else -1,.1*dm)        # X stays here
    mov=W(-1 if hand=='R' else 1,.1*dm)         # xi of the removed X
    h=1e-5; a1=(A(u+h)-A(u-h))/2/h; l1=(np.log(sc(u+h))-np.log(sc(u-h)))/2/h
    if Bs=='L': b=[((np.arange(NB)+.3)/NB*2*np.pi+7j*(1 if p.imag<7 else 1)*3,1./NB*np.ones(NB))]
    else:
        d=.35*dm*np.exp(2j*np.pi*(np.arange(NB)+.11)/NB)
        zt=(-1+np.sqrt(1+4*c*d))/(2*c) if abs(c)>1e-12 else d
        vel=1+l1*zt*(1+2*c*zt)+a1*zt**2 if True else 0
        b=[(u+d,vel*d/NB),(-u-d,(-vel)*(-d)/NB)]
    x0=2.2+11.3j; de=.01*dm*np.exp(2j*np.pi*(np.arange(6)+.2)/6); tot=0
    terms=[]
    for cx,ex in Xb('k'):
        for cv_,ev in Vn(free): terms.append((cx*cv_,ex+ev))
    for cf,l in terms:
        nd=sum(s for _,_,s in l)
        for bz,bw in b:
            for sg,mz in ((1,mov),(-1,np.array([p]))):
                sh=[len(bz),len(mz),N]+[6]*nd; ax=lambda arr,i:np.asarray(arr).reshape([-1 if j==i else 1 for j in range(len(sh))])
                P={'k':ax(keep,2),'z':z,'zb':zb}; E_=[(chi,x0),(bv,ax(bz,0)),(chi,ax(mz,1))]; w=ax(bw,0)*bsg; i=3
                for v,lab,s in l:
                    if s: E_.append((v,P[lab]+ax(de,i))); w=w/ax(de,i)/6; i+=1
                    else: E_.append((v,P[lab]))
                # constraint checks
                tot+=sg*cf*(np.broadcast_to(corr(E_,None)*w,sh)).sum()/N/len(mz)
    return tot

# ---- ghost gauge-volume walls
def maps(be,al,lt,c=0.):
    fe=(3-4*lt**2)/(8*lt**2)
    f=fe*((be-1/be)/(be+1/be))/((4*lt**2-1)/(4*lt**2+1))*(1+c*((be-1/be)**2-(2*lt-1/(2*lt))**2)/(be+1/be)**2)
    a=al*lt
    mob=lambda W:(W*(1-lt*f*be)+a*be)/(a-W*(be+lt*f))      # z from w2COO
    dmob=lambda W:((1-lt*f*be)*(a-W*(be+lt*f))+(W*(1-lt*f*be)+a*be)*(be+lt*f))/(a-W*(be+lt*f))**2
    # OOO: z'=0 glued, z'=1 and z'=inf external: W=-1/w1OOO(z')=-(2-z')/(2 al z')
    W=lambda zz:-(2-zz)/(2*al*zz)
    W2=-1/(2*al); dW2=(1/al)*(1/al)          # dW/dz'=1/(al z'^2); dz'/dw2=1/al at w2=0
    W3=+1/(2*al); dW3=1/al**2                # z'=(w-2al)/(2w): W=-(3w+2al)/(2al(w-2al)) -> dW/dw at 0
    # W(w)=-(3w+2al)/(2al(w-2al)); derivative at 0: -(3(-2al)-(2al))/(2al*4al^2)=8al/(8al^3)=1/al^2
    return [(-be,(1+be**2)/a),(mob(W2),dmob(W2)*dW2),(mob(W3),dmob(W3)*dW3)], mob(W(np.exp(1j*np.pi/3)))

bop=lambda:[(bsg,bv,None,None)]
K2_=[(1.,vec(x=-1,g=2),None,None)]
def wall(be,al,lt,free,side=1,N=8,h=1e-5):
    P,a=maps(be,al,lt); Pp,_=maps(be*(1+h),al,lt); Pm,_=maps(be*(1-h),al,lt)
    vel=[((Pp[i][0]-Pm[i][0])/(2*h*be),(math.log(abs(Pp[i][1]))-math.log(abs(Pm[i][1])))/(2*h*be)) for i in range(3)]
    V=VD(np.zeros(10),None) if free else [[E(vp(a),IS),E(vm(a),-1.)] for a in range(1,5)]+[[E(vm(a),IS),E(vp(a),-1.)] for a in range(1,5)]
    # p->0 with l.p=1: the l vertex becomes the trace over the 8 transverse directions
    e=np.exp(2j*np.pi*(np.arange(N)+.37)/N); sh=lambda ax:e.reshape([-1 if i==ax else 1 for i in range(4)])
    R=.1; D1=1j*(1+R*sh(0))/(1-R*sh(0)); D2=-1j*(1+R*sh(1))/(1-R*sh(1)); x1=1j*(1+.1*sh(2))/(1-.1*sh(2)) if side<0 else -1j*(1+.1*sh(2))/(1-.1*sh(2))
    Dk=D1 if side>0 else D2; out=[]
    for r in range(3):
        i1,i2,i3=r,(r+1)%3,(r+2)%3; z=[P[i][0] for i in(i1,i2,i3)]; v=[vel[i] for i in(i1,i2,i3)]
        dmin=min(abs(z[0]-z[1]),abs(z[1]-z[2]),abs(z[0]-z[2])); rb=.12*min(dmin,1); rx=.03*min(dmin,1)
        def B(T,pos,slots_b,idx):   # sum over punctures of contour b
            t=0
            for m in idx:
                d=rb*sh(3); t=t+(T.ev([pos[0] if isinstance(q,str) and q=='xi' else (z[m]+d if isinstance(q,str) else q) for q in slots_b])*(v[m][0]+v[m][1]*d)*d).mean()
            return t
        pp=[('F','F'),('c','b'),('b','c'),('b','F'),('F','b'),('b','b'),('c','c'),('c','F'),('F','c')]
        T1=Tab([[xi_(),bop(),Y_(),K2_,Y_(),XX(p),XX(q)]+u for p,q in pp for u in V])
        T2=Tab([[xi_(),bop(),Y_(),K2_,XX(p)]+u for p in 'Fcb' for u in V])
        f1=lambda x:B(T1,[x],['xi','b',z[0],z[1],z[2],D1,D2,1j,-1j],(0,1,2)) if T1.g else 0
        f2=lambda x:B(T2,[x],['xi','b',z[0],z[1],Dk,1j,-1j],(0,1)) if T2.g else 0
        out.append((f1(z[2]+rx*sh(2))-f1(a),f2(z[0]+rx*sh(2))-f2(x1)))
    return np.array(out)
def loopint(kind,be,fr,N=10):
    """disc <B_beta W(-beta) W(beta) V^(0,0)(i)>, W=kappa^1 or phi (direction 5), per du, beta=cot(u/2)"""
    Wo=(lambda s:[(1.,vec(q=-2,x=1,g=2),vec(x=1),None)]) if kind=='K' else (lambda s:E(vm(5) if s<0 else vp(5)))
    V=VD(np.zeros(10),None) if fr else [[E(vp(a),IS),E(vm(a),-1.)] for a in(1,2,3,5)]+[[E(vm(a),IS),E(vp(a),-1.)] for a in(1,2,3,5)]
    T=Tab([[bop(),Wo(-1),Wo(1),XX(p),XX(q)]+u for p in 'Fcb' for q in 'Fcb' for u in V])
    e=np.exp(2j*np.pi*(np.arange(N)+.37)/N); z=.1*e[:,None,None]; D1=1j*(1+z)/(1-z); z=.1*e[None,:,None]; D2=-1j*(1+z)/(1-z)
    s=2*be/(1+be*be); d=.25*min(be,1)*e[None,None,:]; r=0
    for z0,v in ((-be,-1.),(be,1.)): r=r+(T.ev([z0+d,-be,be,D1,D2,1j,-1j])*(v+s*d)*d).mean()
    return r/(2/(1+be*be))

def ok(n,a,b,tol):
    a=complex(a);b=complex(b); print(f'[{time.time()-T00:5.1f}s] {n}: {a.real:.4f}{a.imag:+.4f}i against {b:.4f}',flush=True); assert abs(a-b)<tol,(n,a,b)
pi=math.pi
# 1. engine: Clifford algebra; PCO coefficients; bulk difference of two PCO positions = y-derivative of the wall term
ok('Clifford',max(abs(gU[m]@gL[n]+gU[n]@gL[m]-2*(m==n)*np.eye(16)).max() for m in range(10) for n in range(10)),0,1e-12)
p,k,lp,lk=kin(3.)
c=[Tab([[XX('F')]+u+[E(E10[0])] for u in VD(p)]).ev([y,1j,-1j,0.],[(p,1j,-1j)]).item() for y in (.5+.4j,-.8+.3j,2+.1j)]
ok('(A.27) closed: <X(y) V E> does not move',max(abs(c[0]-c[1]),abs(c[0]-c[2])),0,1e-10)
T=Tab([[XX(P),XX(Q)]+u+v for P,Q in PP2 for u in VD(p) for v in BV(VD(k),1j,-1j)]); W=Tab([[xi_(),XX(Q)]+u+v for Q in 'cFb' for u in VD(p) for v in VD(k)])
KN=lambda y:((1-y)/(1+y))**3.; P_=lambda y:[(p,1j,-1j),(k,1j*y,-1j*y)]; w=lambda y:KN(y)*(W.ev([.7+.4j,-1.1+.2j,1j,-1j,1j*y,-1j*y],P_(y))-W.ev([.3-1.7j,-1.1+.2j,1j,-1j,1j*y,-1j*y],P_(y)))
ok('two (A.27) vertices: bulk against wall',KN(.5)*(T.ev([.7+.4j,-1.1+.2j,1j,-1j,.5j,-.5j],P_(.5))-T.ev([.3-1.7j,-1.1+.2j,1j,-1j,.5j,-.5j],P_(.5))),-(w(.5+1e-4)-w(.5-1e-4))/2e-4,1e-4)
# 2. disc two-point function, dilaton(p) with dilaton(k) or axion(k): constant 8, l terms 4(l_p.k) present / absent
a,b=dot(lp,k).real,dot(lk,p).real
def a2dd(V1,V2,y0=1/900.,N=10):
    T=BT([(P,[XX(P)]+u) for P in 'Fcb' for u in V1],V2); Y,w=ygrid(y0,9); r=0
    for s2 in (1,-1):       # average over picture-changer side, which cancels kappa^1 exchange
        rho=.25*((1-Y)/(1+Y))[:,None,None]; e=np.exp(2j*pi*(np.arange(N)+.37)/N); cy=lambda s,y,e:s*1j*y*(1+rho*e)/(1-rho*e)
        y=Y[:,None,None]; r=r+(T.ev([cy(1,1.,e[None,:,None]),1j,-1j,cy(s2,y,e[None,None,:]),1j*y,-1j*y],P_(y),y).mean((1,2))*KN(Y)*w).sum()/2
    return 2*r-I8(3.,y0)
ok('A2 dd, l and l:  4 l_p.k + 4 l_k.p',a2dd(VD(p,lp),VD(k,lk)),4*a+4*b,.1)
ok('A2 dd, (A.27) and l: 4 l_k.p',a2dd(VD(p),VD(k,lk)),4*b,.1)
Y,w=ygrid(1/900.,9)
for fr in (0,1): ok('A2 dilaton-axion, '+('(A.27): 0' if fr else 'l: 4 l_p.k'),2*Phi(3.,vm(1),fr).a2(Y,w)-I8(3.,1/900.),0 if fr else 4*a,.1)
# 3. theta map.  A3 = N [A2 - (4/pi) h];  h/(pi/2) = alpha + beta l_p p + gamma l_k p
def hmat(L,fr,pairs,ny=7):
    R=[];v=[]
    for i,j in pairs:
        T=Theta(3.,i,j,fr); T.build(); Y,w=ygrid(L**-2.,ny); R.append(T.row); v.append(sum((T.bulkx('N',Y,s,N=4,nx=7)*w).sum() for s in (1,-1))/2/(2j*pi))
    return np.array(R),np.array(v)
def rich(f,L): return (4*f(2*L)-f(L))/3
def f0(L): R,v=hmat(L,1,[(0,0)]); return -(v[0]-I8(3.,L**-2.)-2*b)/2
def f1(fr): return rich(lambda L:hmat(L,fr,[(8,4)],6)[1][0],8.)
gl=f1(1); ok('theta, (A.27), off-diagonal element: only the l_k term',gl,-2*.5*2.,.03)
ok('theta, l vertex, same element: l_p and l_k terms',f1(0),-2*(.5*1.2+.5*2.),.03)
al=rich(f0,12.)-.5*1.6; ok('theta, (A.27): coefficient of 1 in h/(pi/2)',al,1,6e-3)
H=[]
for L in (20.,40.):
    r=[axamp(3.,i,j,L,{}) for i,j in ((0,0),(8,4),(9,0))]; x=np.linalg.solve(np.array([q[2].row for q in r]),[q[0]/(2j*pi) for q in r]); x[0]-=I8(3.,L**-2.)+2*b; H.append(-x/2)
H=(4*H[1]-H[0])/3
for q,wn,nm in zip(H,(1,0,.5),('1','l_p p','l_k p')): ok('theta, axion: coefficient of '+nm,q,wn,6e-3)
# 4. phi map, dilaton(p) with an axion partner, component along k;  1 unit = sqrt2 pi <-> pi/2 per phi, 4 sqrt2 L <-> -2L
def phm(fr,L):
    Q=Phi(3.,vm(2),fr); Y,w=ygrid(L**-2.,6); return ((Q.bulk(Y,w)-Q.wall(L)).imag-pi/r2*(I8(3.,L**-2.)+(0 if fr else 4*a))+(6 if fr else 4)*r2*L)/r2/pi
q=[phm(1,L) for L in (16.,32.)]; ok('phi map, (A.27): constant 2 units, so 10(pi-3L)',2*q[1]-q[0],2,.08)
# 5. Y walls, loops and Ramond neck
for be in (.3,1.,2.):
    me=2/(1+be*be); c2=(1+be*be)**2/4/be**2
    for fr,wn in ((0,4*c2),(1,6*c2-4)): ok(f'Y walls, beta={be}, '+('(A.27): 6csc^2-4' if fr else 'l: 4csc^2'),1j*r2*2*(wall(be,30.,5.,fr).sum(0)@[1,-1])/me,wn,.04)
for kd,nm,w0,w1 in (('P','phi-phi',lambda c:-2*c,lambda c:-3*c),('K','kappa-kappa',lambda c:8*(c-1),lambda c:8*(c-1)+4*c)):
    for fr,q in ((0,w0),(1,w1)): ok('loop '+nm+(' (A.27)' if fr else ' l'),loopint(kd,.5,fr)*r2/1j,q(1.5625),1e-3)
PP=[(j+.5)/3*2*pi+25j for j in range(3)]
for u in (.7,2.2):
    for fr,gg,kk in ((0,4,0),(1,6,4)):
        ok('neck g/cot u',-np.mean([form(u,fr,'L',P,'R') for P in PP])*np.tan(u),gg,1e-3); ok('neck k',-np.mean([form(u,fr,'u',P,'R') for P in PP]),kk,1e-3)
# 6. totals, as (coefficient of L, coefficient of pi);  int cot^2=(2,-1), int csc^2=(2,0), int du=(0,1)
J,C,I=np.array([2,-1]),np.array([2,0]),np.array([0,1]); a_=round(al.real); tr=8*I*a_
l=dict(Rwall=4*2*J,kappa=J,Y=C,phi=np.array([-20,4]),theta_dil=8*I+4*I,theta_ax=8*I)
f=dict(Rwall=6*2*J+4*I,kappa=J+C//2,Y=(6*C-4*I)//4,phi=10*np.array([-3,1]),theta_dil=tr,theta_ax=8*I)
for n,t,cc in (('l vertex',l,2),('(A.27)',f,0)):
    S=sum(t.values()); print(n,{x:f'{v[0]:+d}L{v[1]:+d}pi' for x,v in t.items()},'S =',S,' a1*128 =',cc/2+S[1]); assert S[0]==0 and cc/2+S[1]==16
D=np.array([1,-.5]); d=lambda *q:sum(f[x]-l[x] for x in q)
assert np.allclose(d('phi'),-10*D+I) and np.allclose(d('kappa','Y'),2*D) and np.allclose(d('Rwall','theta_dil'),8*D)
print('all checks passed in %.0f s'%(time.time()-T00))
