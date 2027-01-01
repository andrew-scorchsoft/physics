"""Checks for VERTEX-2.md: the l-free dilaton vertex (A.27) on a D(-1)-instanton.
Self-contained free-field engine (sphere and torus doubles of the disc and annulus, bosonised ghosts), then asserts.
Nothing here uses lambda-tilde cancellation or another file's numbers.  NUMERICAL checks, not proofs."""
import time
T0=time.time()
import numpy as np, math
from itertools import count
LD=np.float64; CD=np.complex128; LPI=LD(4)*np.arctan(LD(1))
CLV=0.0   # classical dX of a stretched string, used in check 5
# ---- geometry: sphere (doubled disc) or torus (doubled annulus) ----
class Disc:
    bg=-2
    def E(s,z): return z
    def bcN(s,bs,cs): return 1.0
    nc=3
    def xe(s,X,Y,Q): return 1.0
    def S(s,z): return 1/z
    def XX(s,z): return -0.5/z**2
    def Xe(s,z): return 1/z        # d ln E
    cl=0.0
class Ann:
    bg=0; nc=0
    def __init__(s,nu,v,cl=None,K=9): s.nu=nu; s.q=math.sqrt(v); s.cl=CLV if cl is None else cl; s.K=K; s.d1=s.th(1,0,1); s.e0=s.th(nu,0)
    def th(s,nu,w,d=0):
        w=np.asarray(w,CD)/2; r=0
        for n in range(-s.K,s.K+1):
            m=n+.5 if nu in(1,2) else n
            sg={1:(-1)**n*(-1j),2:1,3:1,4:(-1)**n}[nu]
            r=r+sg*s.q**(m*m)*(1j*m)**d*np.exp(2j*m*w)   # d/dw -> (i m)
        return r
    def E(s,z): return s.th(1,z)/s.d1
    def bcN(s,bs,cs): 
        return s.th(1,sum(bs)-sum(cs))/s.d1 if 0 else s.th(1,sum(bs)-sum(cs))/s.d1
    def xe(s,X,Y,Q):
        t=sum(X)-sum(Y)+sum(q*z for q,z in Q); r=1.0
        for y in Y: r=r*s.th(s.nu,t-y)
        for x in X: r=r/s.th(s.nu,t-x)
        return r
    def S(s,z): return s.th(s.nu,z)/(s.e0*s.E(z))
    def Xe(s,z): return s.th(1,z,1)/s.th(1,z)
    def XX(s,z):
        t=s.th(1,z);a=s.th(1,z,1)/t
        return 0.5*(s.th(1,z,2)/t-a*a)+s.cl2
    cl2=0.0
# factor: (kind,pos,nder,extra)   kinds: b c xi eta e psi dX
_id=count()
N0=10
def contract(geo,facs,mom=(),r=0.04,x0=None,N=N0,weights=None,axbase=0):
    """value of <facs> (array over broadcast shape of positions, trailing axes for derivatives are summed)"""
    nd=sum(1 for f in facs if f[2])
    th=2*LPI*np.arange(N,dtype=LD)/N
    k=0; F=[]; W=1.0
    rf=[r]*len(facs)
    if r=='auto':
        P=[np.asarray(f[1],complex) for f in facs]; rf=[]
        for i,f in enumerate(facs):
            if not f[2]: rf.append(0); continue
            a=P[i]; d=[np.where(abs(a-b)>1e-13,abs(a-b),np.inf) for b in P]
            m=.03*np.min(np.broadcast_arrays(*d),axis=0); rf.append(m.reshape(m.shape+(1,)*nd))
    def ex(p): 
        p=np.asarray(p,CD); return p.reshape(p.shape+(1,)*nd)
    for i,f in enumerate(facs):
        p=ex(f[1])
        if f[2]:
            sh=[1]*nd; sh[k]=N; k+=1
            u=np.exp(CD(1j)*(th+LD(0.37)*i)).reshape(sh); rr=np.asarray(rf[i],LD)*(1+LD(0.13)*i)
            p=p+rr*u; W=W*(1.0/N if f[2]=='avg' else math.factorial(f[2])*(rr*u)**(-f[2])/N)
        F.append((f[0],p,f[3] if len(f)>3 else None))
    val=corr(geo,F,mom,x0)*W
    if nd: val=val.sum(axis=tuple(range(-nd,0)))
    return val
def corr(geo,F,mom,x0):
    grp={'b':0,'c':0,'xi':1,'eta':1,'e':2,'psi':3,'dX':4,'dphi':5}
    odd=lambda f: f[0] in('b','c','xi','eta','psi') or (f[0]=='e' and f[2]%2)
    sgn=1
    o=[f for f in F if odd(f)]
    for i in range(len(o)):
        for j in range(i): 
            if grp[o[j][0]]>grp[o[i][0]]: sgn=-sgn
    bc=[f for f in F if grp[f[0]]==0]; xe=[f for f in F if grp[f[0]]==1]
    ph=[f for f in F if f[0]=='e']; ps=[f for f in F if f[0]=='psi']; dx=[f for f in F if f[0]=='dX']
    def split(l,first):
        s=1;a=[];b=[]
        for f in l:
            if f[0]==first: 
                if len(b)%2: s=-s
                a.append(f[1])
            else: b.append(f[1])
        return s,a,b
    s,bs,cs=split(bc,'b'); sgn*=s
    if len(cs)-len(bs)!=geo.nc: return 0.0*sum(f[1] for f in F)
    if x0 is not None: xe=[('xi',x0,None)]+xe
    s,X,Y=split(xe,'xi'); sgn*=s
    if len(X)!=len(Y)+1 or sum(f[2] for f in ph)!=geo.bg: return 0.0*sum(f[1] for f in F)
    E=geo.E; v=sgn*1.0
    def cau(A,B):
        r=1.0
        for L in(A,B):
            for i in range(len(L)):
                for j in range(i+1,len(L)): r=r*E(L[i]-L[j])
        for a in A:
            for b in B: r=r/E(a-b)
        return r
    if geo.nc==0:  # torus: order b1..bn cn..c1 convention -> reuse cau sign; n=1 norm
        v=v*cau(bs,cs)*geo.bcN(bs,cs)
    else: v=v*cau(bs,cs)
    v=v*cau(X,Y)*geo.xe(X,Y,[(f[2],f[1]) for f in ph])
    for i in range(len(ph)):
        for j in range(i+1,len(ph)): v=v*E(ph[i][1]-ph[j][1])**(-ph[i][2]*ph[j][2])
    for f in F:
        if f[0]=='dphi': v=v*sum((-q[2]/(f[1]-q[1]) for q in ph),0.0)
    # psi (index label; vector allowed as numpy array of len 10) 
    def g(a,b): 
        return complex(np.sum(a*b)) if (np.iscomplexobj(a) or np.iscomplexobj(b)) else float(a@b)
    def pf(l):
        if not l: return 1.0
        if len(l)%2: return 0.0
        r=0.0
        for j in range(1,len(l)):
            m=g(l[0][2],l[j][2])
            if m: r=r+(-1)**(j-1)*m*saf(geo.S,l[0][1]-l[j][1])*pf(l[1:j]+l[j+1:])
        return r
    def wx(l):
        if not l: return 1.0
        r=0.0; a=l[0]
        one=0.0
        for (k,z,zb) in mom: 
            m=g(a[2],k)
            if m: one=one-0.5j*m*(sep(geo,a[1],z)-sep(geo,a[1],zb))
        if geo.nc==0 and np.ndim(geo.cl): one=one+g(a[2],geo.cl)
        r=one*wx(l[1:])
        for j in range(1,len(l)):
            m=g(a[2],l[j][2])
            if m: r=r+m*saf(geo.XX,a[1]-l[j][1])*wx(l[1:j]+l[j+1:])
        return r
    return v*pf(ps)*wx(dx)
def saf(f,d):   # coincident fields of one operator are normal ordered
    if np.ndim(d)==0 or d.size==1: return 0.0 if abs(complex(np.ravel(d)[0]))<1e-13 else f(d)
    return f(d)
def sep(geo,a,z):
    d=a-z
    if np.ndim(d)==0 or d.size==1: return 0.0 if abs(complex(np.ravel(d)[0]))<1e-12 else geo.Xe(d)
    return geo.Xe(d)
# ---- operators as lists of (coef,[factors]) ----
def mul(*ops):
    out=[(1.0,[])]
    for o in ops: out=[(a*b,f+g) for a,f in out for b,g in o]
    return out
def ev(geo,op,mom=(),x0=7.3+3.1j,**k):
    return sum(a*contract(geo,f,mom,x0=x0,**k) for a,f in op)
u=np.eye(10); R2=math.sqrt(2)
def scale(s,o): return [(s*a,f) for a,f in o]
def X(y,idx=range(10)):
    o=[(1,[('c',y,0),('xi',y,1)]),(2,[('b',y,0),('eta',y,1),('e',y,0,2)]),
       (1,[('b',y,1),('eta',y,0),('e',y,0,2)]),(1,[('b',y,0),('eta',y,0),('e',y,1,2)])]
    return o+[(1j*R2,[('e',y,0,1),('psi',y,0,u[m]),('dX',y,0,u[m])]) for m in idx]
def Eop(z,m,s=1): return [(s,[('c',z,0),('e',z,0,-1),('psi',z,0,u[m])])]
def H(z): return [(1,[('c',z,0),('eta',z,0)])]
def Y(z): return [(1,[('c',z,0),('e',z,0,-2),('xi',z,1)])]
def K(z): return [(1,[('c',z,0),('c',z,1),('e',z,0,-2),('xi',z,1)])]
def V(z,zb,eps=None,a=-1,ap=1,idx=range(10)):
    """(-1,-1) vertex; eps matrix for the l-type vertex, else the (A.27) one.  tilde psi -> -psi"""
    if eps is None: o=[t for m in idx for t in mul(Eop(z,m),Eop(zb,m,-1))]+scale(a,mul(Y(z),H(zb)))+scale(ap,mul(H(z),Y(zb)))
    else: o=[t for m in idx for n in idx if eps[m,n] for t in scale(eps[m,n],mul(Eop(z,m),Eop(zb,n,-1)))]
    return o
def circ(n,rho,ph=0.1): return rho*np.exp(1j*(2*np.pi*np.arange(n)/n+ph))
def dcirc(side,n,rho,ph=0.1):
    """points at constant |disc coordinate| about side*i"""
    w=circ(n,rho,ph); return side*1j*(1+w)/(1-w)
def dot(a,b): return (a*b).sum()
D=Disc()
def prune(o,bg=-2,nc=3):
    r=[]
    for a,f in o:
        if sum(g[3] for g in f if g[0]=='e')!=bg: continue
        if sum(g[0]=='c' for g in f)-sum(g[0]=='b' for g in f)!=nc: continue
        if sum(g[0]=='xi' for g in f)!=sum(g[0]=='eta' for g in f): continue
        r.append((a,f))
    return r
def XH(z,a,p=None,idx=(),t=1):
    # t=-1 on the image side (psi~ -> -psi, dX~ -> -dX: the product psi.dX keeps its sign)
    o=[(-.5,[('c',z,0),('c',z,2)]),(1.5,[('eta',z,0),('eta',z,2),('e',z,0,2)]),(2,[('eta',z,0),('eta',z,1),('e',z,1,2)]),
       (2,[('b',z,'avg'),('c',z,0),('eta',z,0),('eta',z,1),('e',z,0,2)]),
       (a,[('c',z,0),('c',z,1)]),(-a,[('eta',z,0),('eta',z,1),('e',z,0,2)])]
    return o+[(1j*R2,[('c',z,0),('eta',z,0),('e',z,0,1),('psi',z,0,u[m]),('dX',z,0,u[m])]) for m in idx]
def V00(z,zb,a,eps=None,idx=range(10),ab=None):
    """p=0, both PCOs averaged on the closed string; y-z=zeta+a zeta^2"""
    if ab is None: ab=np.conj(a)
    F=lambda z,m,t:[(t*1j*R2,[('c',z,0),('dX',z,0,u[m])]),(t,[('eta',z,0),('e',z,0,1),('psi',z,0,u[m])])]
    if eps is None:
        return [t for m in idx for t in mul(F(z,m,1),F(zb,m,-1))]+scale(-1,XH(zb,ab,idx=idx))+XH(z,a,idx=idx)
    return [t for m in idx for n in idx if eps[m,n] for t in scale(eps[m,n],mul(F(z,m,1),F(zb,n,-1)))]
def Bc(x,v,vp,kind):
    """B acting on E^m ('E',m) or K at x (b contour removes a c): operator forms"""
    if kind=='K': return [(v,[('c',x,1),('e',x,0,-2),('xi',x,1)]),(-vp,[('c',x,0),('e',x,0,-2),('xi',x,1)])]
    return [(v,[('e',x,0,-1),('psi',x,0,u[kind])])]
def OO(be,k1,k2,VV,**kw):
    """<B_be W1(-be) W2(be) V00>; W's are odd"""
    s=2*be/(1+be*be); W=lambda x,k: K(x) if k=='K' else Eop(x,k)
    op=mul(Bc(-be,-1,s,k1),W(be,k2),VV)+scale(-1,mul(W(-be,k1),Bc(be,1,s,k2),VV))
    return ev(D,prune(op),[],N=8,**kw)
def V0m(z,zb,a,eps=None,idx=range(10),side='L',ab=None):
    """p=0 vertex with one PCO on it: 'L' raises the left half, 'R' the right half"""
    if ab is None: ab=np.conj(a)
    F=lambda z,m,t:[(t*1j*R2,[('c',z,0),('dX',z,0,u[m])]),(t,[('eta',z,0),('e',z,0,1),('psi',z,0,u[m])])]
    ee=np.eye(10) if eps is None else eps
    o=[]
    for m in idx:
        for n in idx:
            if ee[m,n]==0: continue
            # X_0 E = -F ; E~ -> -E(zb), F~ -> -F(zb)
            o+=scale(ee[m,n],mul(F(z,m,-1),Eop(zb,n,-1)) if side=='L' else mul(Eop(z,m),F(zb,n,1)))
    if eps is None:
        one=[(1.0,[])]
        o+= (scale(-1,H(zb))+mul(XH(z,a,idx=idx),Y(zb))) if side=='L' else (scale(-1,mul(Y(z),XH(zb,ab,idx=idx)))+H(z))
    return o
def Zn(nu,v):
    G=Ann(nu,v); q=math.sqrt(v)
    eta=v**(1/24)*np.prod([1-v**n for n in range(1,60)])
    return (G.e0**5/eta**12).real       # Verlinde part supplies 1/theta_nu(0)
ep=np.diag([0,0]+[1]*8).astype(float)
cot=lambda u:1/np.tan(u)
RAD=[0.008]
def AV(G,v,o,nbt=16,bu=None):
    """annulus <B_t (b_u contour) o>, mean over the slice"""
    t=-math.log(v)/(2*np.pi); w=((np.arange(nbt)+.3)/nbt*2*np.pi+1j*np.pi*t*1.37).reshape(-1,1)
    tot=0
    for zc,wt in (bu or [(None,None)]):
        pre=[(1,[('b',w,0)])]+[] 
        op=mul(pre,[(1,[('b',zc.reshape(1,-1),0)])],o) if zc is not None else mul(pre,o)
        op=[(a,f) for a,f in op if sum(q[3] for q in f if q[0]=='e')==0]
        r=sum(a*contract(G,f,x0=2.2+1j*.77*np.pi*t,r=RAD[0],N=6) for a,f in op)
        tot=tot+((r*wt).sum(-1) if zc is not None else r[...,0]).mean()
    return complex(tot)
def Bu(u0,a1,n=8,R=.25):
    d=circ(n,R,.05)
    # velocity of the local coordinate: left half +1+a' d^2 , image half -(1+a' d^2)
    return [(u0+d,(1+a1*d*d)*d/n),(-u0+d,-(1+a1*d*d)*d/n)]
def OmC(nu,v,u0,e,A=lambda u:.5*cot(u)):
    G=Ann(nu,v); h=1e-4
    o=V00(u0,-u0,A(u0),eps=e,ab=-A(u0))
    return AV(G,v,o,bu=Bu(u0,(A(u0+h)-A(u0-h))/2/h))*Zn(nu,v)
def Omp(nu,v,u0,p,e,hand='R',A=lambda u:.5*cot(u)):
    G=Ann(nu,v); h=1e-4
    o=mul(X(p),V0m(u0,-u0,A(u0),eps=e,side='R' if hand=='L' else 'L',ab=-A(u0)))
    return AV(G,v,o,bu=Bu(u0,(A(u0+h)-A(u0-h))/2/h))*Zn(nu,v)
def gA(nu,v,u0,p,e,hand='R',A=lambda u:.5*cot(u)):
    z,zb=u0,-u0; a=A(u0)
    if hand=='L': W=V0m(z,zb,a,eps=e,side='R',ab=-a); zz,aa=z,a; pole=[] if e is not None else [(-1,[('c',z,0)])]
    else: W=V0m(z,zb,a,eps=e,side='L',ab=-a); zz,aa=zb,-a; pole=[] if e is not None else [(1,[('c',zb,0)])]
    o=mul([(1,[('xi',zz,'avg')])],W)+scale(-aa,pole)+scale(-1,mul([(1,[('xi',p,0)])],W))
    G=Ann(nu,v); return AV(G,v,o)*Zn(nu,v)
def kval(nu,v,u0,p,e,hand,A):
    z,zb=u0,-u0;a=A(u0);h=1e-4; a1=(A(u0+h)-A(u0-h))/2/h
    if hand=='L': W=V0m(z,zb,a,eps=e,side='R',ab=-a); zz,aa=z,a; pole=[] if e is not None else [(-1,[('c',z,0)])]
    else: W=V0m(z,zb,a,eps=e,side='L',ab=-a); zz,aa=zb,-a; pole=[] if e is not None else [(1,[('c',zb,0)])]
    o=mul([(1,[('xi',zz,'avg')])],W)+scale(-aa,pole)+scale(-1,mul([(1,[('xi',p,0)])],W))
    G=Ann(nu,v); t=-math.log(v)/2/np.pi; tot=0
    for zc,wt in Bu(u0,a1,n=16):
        op=[(x,f) for x,f in mul([(1,[('b',zc,0)])],o) if sum(q[3] for q in f if q[0]=='e')==0]
        tot+=(sum(x*contract(G,f,x0=2.2+1j*.77*np.pi*t,r=.008,N=6) for x,f in op)*wt).sum()
    return complex(tot)*Zn(nu,v)
NN=4
pv=np.zeros(10,complex); pv[0]=.6; pv[1]=.6j
kv=np.zeros(10,complex); kv[2]=.5; kv[3]=.5j
def X0E(z,m,a,p):
    """X_0 E^m e^{ipX} at a holomorphic point whose effective momentum is p"""
    o=[(-1j*R2,[('c',z,0),('dX',z,0,u[m])]),(-1,[('eta',z,0),('e',z,0,1),('psi',z,0,u[m])]),(-1/R2,[('c',z,0),('psi',z,0,p),('psi',z,0,u[m])])]
    if p[m]: o+=[(-p[m]/R2,[('c',z,0),('dphi',z,0)]),(a*p[m]/R2,[('c',z,0)])]
    return o
def X0H(z,a,p,idx):
    o=XH(z,a,idx=idx)
    if np.any(p): o=o+[(1/R2,[('c',z,0),('eta',z,0),('e',z,1,1),('psi',z,0,p)]),(1/R2,[('c',z,0),('eta',z,0),('e',z,0,1),('psi',z,1,p)]),
          (-a/R2,[('c',z,0),('eta',z,0),('e',z,0,1),('psi',z,0,p)])]
    return o
def V1(y,side,p,idx,eps=None):
    """one PCO on the L (side=1) or R (side=-1) half of the closed string at iy"""
    z,zb=1j*y,-1j*y; a=-.5j/y; ab=.5j/y; o=[]
    ee=np.eye(10) if eps is None else eps
    for m in idx:
        for n in idx:
            if ee[m,n]:
                o+=scale(ee[m,n],mul(X0E(z,m,a,p),Eop(zb,n,-1)) if side==1 else scale(-1,mul(Eop(z,m),X0E(zb,n,ab,-p))))
    if eps is None:
        o+=(scale(-1,H(zb))+mul(X0H(z,a,p,idx),Y(zb))) if side==1 else (scale(-1,mul(Y(z),X0H(zb,ab,-p,idx)))+H(z))
    return o
def free0(x,mu,sides,mv,y,idx,e1=None,e2=None,p=pv,k=kv):
    """-<B_x (xi_phi - xi_c) E^mu(x) V1(i) V2(iy)>/(-1): returns Lam=-<(xi(x)-xi_c)(e^-phi psi)(x)V V>"""
    s1,s2=sides; A=V1(1.,s1,p,idx,e1); B=V1(y,s2,k,idx,e2)
    f=[(1,[('e',x,0,-1),('psi',x,0,u[mu])])]; mom=[(p,1j,-1j),(k,1j*y,-1j*y)]
    yc=1. if mv==1 else y; s=-(s1 if mv==1 else s2); zc=1j*yc*s; a=-.5j/yc*s
    o=mul([(1,[('xi',x,0)]),(-1,[('xi',zc,'avg')])],f,A,B)
    # coordinate shift of xi_0 on closed string mv: -a*pole with pole from the unraised H on the moved half
    ee=e1 if mv==1 else e2
    if ee is None:
        # moved half L (s=1): H(z) in V^{R-raised}, xi(y)c eta=-c/(y-z); moved half R: -H(zb), pole +c
        pole=[((-1 if s==1 else 1),[('c',zc,0)])]
        sh=mul(f,pole,B) if mv==1 else mul(f,A,pole)
        o+=scale(+a,sh)
    o=prune0(o)
    return -ev(D,o,mom,x0=37.3+23.1j,r='auto',N=NN)
def prune0(o):
    r=[]
    for c,f in o:
        if sum(g[3] for g in f if g[0]=='e')!=-2: continue
        if sum(g[0]=='c' for g in f)-sum(g[0]=='b' for g in f)!=3: continue
        if sum(g[0]=='xi' for g in f)!=sum(g[0]=='eta' for g in f): continue
        if sum(g[0]=='psi' for g in f)%2: continue
        r.append((c,f))
    return r
def V2r(y,p,idx,eps=None):
    z,zb=1j*y,-1j*y; a=-.5j/y; ab=.5j/y; ee=np.eye(10) if eps is None else eps; o=[]
    for m in idx:
        for n in idx:
            if ee[m,n]: o+=scale(-ee[m,n],mul(X0E(z,m,a,p),X0E(zb,n,ab,-p)))
    if eps is None: o+=scale(-1,X0H(zb,ab,-p,idx))+X0H(z,a,p,idx)
    return o
def byc(y,o,mom,n=10):
    t=0
    for s in (1,-1):
        for d in circ(n,.3*min(y,1-y),.05): 
            z=1j*s*y+d; t+=ev(D,prune0(mul([(1,[('b',z,0)])],o)),mom,x0=37.3+23.1j,r='auto',N=6)*z/y*d/n
    return complex(t)
def alls(x,y,mu):
    mom=[(pv,1j,-1j),(kv,1j*y,-1j*y)]; A=V1(1.,sides[0],pv,idx,E1); B=V1(y,sides[1],kv,idx,E2)
    Of=byc(y,mul([(1j*R2,[('dX',x,0,u[mu])])],A,B),mom)
    Oc=-byc(y,mul([(1,[('e',x,0,-1),('psi',x,0,u[mu])])],A,V2r(y,kv,idx,E2)),mom)
    return Of,Oc
def Ly(x,y,mu):
    mom=[(pv,1j,-1j),(kv,1j*y,-1j*y)]; A=V1(1.,sides[0],pv,idx,E1); B=V1(y,sides[1],kv,idx,E2)
    s=-sides[1]; zc=1j*y*s; a=-.5j/y*s; E=Eop(x,mu)
    o=mul([(1,[('xi',x,0)]),(-1,[('xi',zc,'avg')])],E,A,B)+scale(-a,mul(E,A,[((-1 if s==1 else 1),[('c',zc,0)])]))
    return byc(y,o,mom)
def W(l,mu,sides,e1,e2,dims=(10,),n=10):
    y=l**-2.; L=math.log; r=0
    def seg(a,b,mv,dm):
        t,w=np.polynomial.legendre.leggauss(n); s=(a+b)/2+(b-a)/2*t; x=np.exp(s)
        return 2*(w*(b-a)/2*x*free0(x,mu,sides,mv,y,tuple(range(dm)),e1,e2)).sum()
    out=[]
    for dm in dims:
        tot=2*y*1e-3*complex(free0(1e-4*y,mu,sides,2,y,tuple(range(dm)),e1,e2))
        tot+=seg(L(y*1e-3),L(y*3),2,dm)+seg(L(y*3),L(1/l),2,dm)+seg(L(1/l),L(1.5),1,dm)+seg(L(1.5),L(1e3),1,dm)
        out.append(complex(tot))
    return out
def to10(d,v): # quadratic in the number of matter directions
    return sum(v[i]*np.prod([(10-d[j])/(d[i]-d[j]) for j in range(3) if j!=i]) for i in range(3))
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
K2=lambda z:[(1,[('c',z,0),('c',z,1),('eta',z,0)])]
def BY(z,v,vp): return [(v,[('e',z,0,-2),('xi',z,1)])]
def BK2(z,v,vp): return [(v,[('c',z,1),('eta',z,0)]),(-vp,[('c',z,0),('eta',z,0)])]
def yint(be,al,lt,eps=None,side=1,c=0.,full=False):
    P,a=maps(be,al,lt,c); h=be*1e-5
    Pp,_=maps(be+h,al,lt,c); Pm,_=maps(be-h,al,lt,c)
    vel=[((Pp[i][0]-Pm[i][0])/(2*h),(math.log(abs(Pp[i][1]))-math.log(abs(Pm[i][1])))/(2*h)) for i in range(3)]
    z,zb=1j,-1j; C00=V00(z,zb,-.5j,eps=eps)
    hand='L' if side==1 else 'R'             # the PCO kept on the closed string in the interior
    kz=z if side==1 else zb                  # other half: its PCO is the one moved to z1
    Ckeep=V0m(z,zb,-.5j,eps=eps,side=hand)
    oth=zb if side==1 else z; aoth=.5j if side==1 else -.5j
    pole=[] 
    if eps is None: pole=[(+1,[('c',zb,0)])] if oth==zb else [(-1,[('c',z,0)])]
    res=[]
    for r in range(3):
        i1,i2,i3=r,(r+1)%3,(r+2)%3
        z1,z2,z3=P[i1][0],P[i2][0],P[i3][0]; v1,v2,v3=vel[i1],vel[i2],vel[i3]
        def Bop(pre,ops,post):
            # B passes pre (odd count parity pp), acts on Y(z1),K2(z2),Y(z3); closed string does not move
            A=[Y(z1),K2(z2),Y(z3)]; BA=[BY(z1,*v1),BK2(z2,*v2),BY(z3,*v3)]; par=[0,1,0]
            out=[]; s=1
            for i in range(3):
                if A[i] is not None and i in ops:
                    out+=scale(s,mul(*[BA[j] if j==i else A[j] for j in range(3) if j in ops]))
                if par[i]: s=-s
            return out
        xiat=lambda y:[(1,[('xi',y,0)])]
        # leg 1: X(a) -> z3, both PCOs on the closed string (Y xi regular at z3 : xi(z3)Y(z3) from average)
        xz=lambda y:[(1,[('xi',y,'avg')])]
        d1=xz(z3)+scale(-1,xiat(a))
        L1=mul(Bop(0,(0,1,2),0),C00)
        t1=scale(-1,mul(d1,L1))      # B passes xi
        # leg 2: X on the other half of the closed string -> z1, X_0 Y(z3)=1
        # (xi(z1)-xi_0^{oth}) ... with remaining vertex lacking that PCO
        rem=Ckeep
        base=mul(Bop(0,(0,1),0),rem)
        d2z1=scale(-1,mul(xz(z1),base))
        d2c=scale(-1,mul([(1,[('xi',oth,'avg')])],base))
        # coordinate shift of xi_0 on the closed string: -a*pole, pole sits where the closed string is
        if pole:
            pl=mul(Bop(0,(0,1),0),pole)
            d2c+=scale(aoth,pl)   # -( xi passes B) * (-a) 
        tot1=ev(D,prune(t1),N=8,r='auto',x0=3.3+2.1j)
        tot2=ev(D,prune(d2z1),N=8,r='auto',x0=3.3+2.1j)-ev(D,prune(d2c),N=8,r='auto',x0=3.3+2.1j)
        res.append((tot1,tot2))
    return np.array(res)

# =====================================================================================================
def ok(name,a,b,tol):
    a=complex(a);b=complex(b); print(f"[{time.time()-T0:5.1f}s] {name}: {a:.5f} against {b:.5f}"); assert abs(a-b)<tol,(name,a,b)
pi=math.pi; r2=math.sqrt(2)
# 1. (A.27) is closed: <X(y) V E> does not depend on y.  Flipping one ghost sign, or dropping the ghosts, breaks it.
def spread(VV):
    r=[complex(ev(D,mul(X(y),VV,Eop(0.0,0)),[(pv,1j,-1j)],N=8)) for y in (.5+.4j,-.8+.3j,2+.1j)]
    return max(abs(r[0]-r[1]),abs(r[0]-r[2])),r[0]
lp=np.zeros(10,complex); lp[0]=.5/.6; lp[1]=-.5j/.6; el=np.eye(10)-np.outer(lp,pv)-np.outer(pv,lp)
s,Aphi=spread(V(1j,-1j)); ok('closure spread, (A.27)',s,0,1e-4)
s2,Aphil=spread(V(1j,-1j,eps=el)); ok('closure spread, l vertex',s2,0,1e-6)
assert spread(V(1j,-1j,a=1))[0]>.1 and spread(V(1j,-1j,a=0,ap=0))[0]>.1
ok('disc dilaton-phi: (A.27) equals l vertex, so A_dtau is the same',Aphi,Aphil,1e-4)
# 2. disc dilaton-kappa^1 and dilaton-kappa^1-phi are the same for both vertices
for side in 'LR':
    a,b=[ev(D,prune(mul(V0m(1j,-1j,-.5j,eps=e,side=side),K(.3))),N=8) for e in (ep,None)]; ok('A_dkappa '+side,a,b,1e-4)
f=lambda x,e:complex(ev(D,prune0(mul([(1,[('e',x,0,-1),('psi',x,0,u[0])])],V2r(1.,pv,range(10),e),K(0.))),[(pv,1j,-1j)],x0=37.3+23.1j,r='auto',N=6))
for e in (el,None): ok('A_dkappa-phi integrand is odd in x',f(.7,e)+f(-.7,e),0,1e-4)
# 3. disc two-open integrands: phi and kappa^1 (beta=cot(u/2), d beta measure removed)
for be in (.5,1.7):
    c2=(1+be*be)**2/4/be**2; me=2/(1+be*be)
    ok('phi-phi/csc^2, l',OO(be,2,2,V00(1j,-1j,-.5j,eps=ep))/me/c2,4j,1e-3)
    ok('phi-phi/csc^2, (A.27)',OO(be,2,2,V00(1j,-1j,-.5j))/me/c2,6j,1e-3)
    ok('kappa-kappa, l',OO(be,'K','K',V00(1j,-1j,-.5j,eps=ep))/me,-16j*(c2-1),3e-3)
    ok('kappa-kappa, (A.27)',OO(be,'K','K',V00(1j,-1j,-.5j))/me,-16j*(c2-1)-8j*c2,3e-3)
# 4. bulk against wall at finite modulus:  Omega_closed - Omega_neck = d_u g - d_L k
A_=lambda u:.5*cot(u); h=1e-3
for nu,v,u0,p,hand in ((2,.05,.9,1.3+.9j,'R'),(3,.05,.8,2.3+.6j,'R'),(4,.05,1.3,2.5+.5j,'L')):
    for e,nm in ((ep,'l'),(None,'(A.27)')):
        lhs=OmC(nu,v,u0,e,A_)-Omp(nu,v,u0,p,e,hand,A_)
        dg=(gA(nu,v,u0+h,p,e,hand,A_)-gA(nu,v,u0-h,p,e,hand,A_))/2/h
        k=[0,0] if e is not None else [kval(nu,v*math.exp(-s*h),u0,p,e,hand,A_) for s in (1,-1)]
        ok(f'identity nu={nu} {nm}',lhs,dg-(k[0]-k[1])/2/h,2e-3*max(1,abs(lhs)))
# 4b. closed-string-side integrand summed over spin structures vanishes, so the annulus interior gives 0
for e,nm in ((ep,'l'),(None,'(A.27)')):
    r=[OmC(nu,.05,.9,e,A_) for nu in (2,3,4)]; assert abs(r[1])>100; ok(f'interior spin sum {nm} (scale {abs(r[1]):.0f})',r[1]-r[2]-r[0],0,1e-2)
# 5. Ramond neck, long strip: g and k averaged over the PCO position; a stretched string of weight h=cl^2
v=1e-7; Ls=-math.log(v); n0=Zn(2,v)/Ann(2,v).e0.real; P=[(j+.5)/4*2*pi+.5j*Ls for j in range(4)]
for e,nm,gg,kk in ((ep,'l',4,0),(None,'(A.27)',6,4)):
    for u0 in (.7,2.2):
        ok(f'neck g/cot u {nm}',np.mean([gA(2,v,u0,p,e,'R',A_) for p in P])/n0/cot(u0),gg,1e-3)
        ok(f'neck k {nm}',np.mean([kval(2,v,u0,p,e,'R',A_) for p in P])/n0,kk,1e-3)
def stretched(fn,e,cl):
    global CLV
    CLV=np.zeros(10); CLV[5]=cl; r=fn(e); CLV=0.0; return r
bulkR=lambda e:OmC(2,v,1.3,e,A_)/n0; neckR=lambda e:np.mean([Omp(2,v,1.3,p,e,'R',A_) for p in P])/n0
for e,nm,a,b in ((ep,'l',4,4),(None,'(A.27)',4,0)):
    cl=.5
    ok(f'weight-h part of bulk, {nm}',(stretched(bulkR,e,cl)-bulkR(e))/cl**2,a,2e-2)
    ok(f'weight-h part of neck, {nm}',(stretched(neckR,e,cl)-neckR(e))/cl**2,b,2e-2)
# 6. left wall (u->0): same multiple of <X K(0)> for both vertices, so the kappa^1 tadpole removes it as before
def gl(e,u0):
    RAD[0]=u0*.06; s=[gA(nu,.05,u0,2.3+.6j,e,'L',A_) for nu in (2,3,4)]; RAD[0]=.008; return s[0]-s[1]+s[2]
kp=[AV(Ann(nu,.05),.05,mul(X(2.3+.6j),K(0.)))*Zn(nu,.05) for nu in (2,3,4)]; kp=kp[0]-kp[1]+kp[2]
for e,nm in ((ep,'l'),(None,'(A.27)')):
    q=[gl(e,x) for x in (.08,.04,.02)]; ok('left wall ratio '+nm,(q[2]*8/3-2*q[1]+q[0]/3)/kp,-4,2e-2)
# 7. ghost gauge-volume entry: three walls, per du;  l: csc^2 ;  (A.27): (6 csc^2 - 4)/4
for be in (.3,1.,2.):
    me=2/(1+be*be); c2=(1+be*be)**2/4/be**2
    for e,nm,want in ((ep,'l',4*c2),(None,'(A.27)',6*c2-4)):
        for side in (1,-1): ok(f'Y walls beta={be} side={side} {nm}',yint(be,30.,5.,e,side).sum()/me/1j,want,4e-2)
# 8. phi map: one Stokes identity with two l vertices, then the (A.27) walls at y=l^-2, |x|=1/l
pr=np.diag([1,1,1,1]+[0]*6); lk=np.zeros(10,complex); lk[2]=1; lk[3]=-1j
idx=(0,1,2,3); sides=(1,-1); E1=pr-np.outer(lp,pv)-np.outer(pv,lp); E2=pr-np.outer(lk,kv)-np.outer(kv,lk); h=.01
a,b=alls(.55,.5,0); dy=(free0(.55,0,sides,2,.5+h,idx,E1,E2)-free0(.55,0,sides,2,.5-h,idx,E1,E2))/2/h; dx=(Ly(.55+h,.5,0)-Ly(.55-h,.5,0))/2/h
ok('phi-map bulk against wall (finite modulus)',a-b,complex(dy)-dx,1e-2)
con=[];hd=[]
for l in (16.,32.):
    w=[(to10((4,5,6),W(l,0,s,None,None,(4,5,6)))/pv[0]).imag for s in ((1,1),(1,-1))]
    con.append(sum(w)/2-48*r2*l); hd.append((w[0]-w[1])/2)
ok('phi map (A.27), slope in l is 48 sqrt2',(con[1]-con[0])/16,0,.1)
ok('phi map (A.27), constant -16 sqrt2 pi',2*con[1]-con[0],-16*r2*pi,.5)
ok('phi map, same-side minus opposite-side PCO is the kappa exchange 32 sqrt2 pi',hd[1],32*r2*pi,.3)
# 9. assemble (coefficient of l, coefficient of pi).  J=int cot^2=2l-pi ; int csc^2=2l ; int du=pi
J=np.array([2,-1]); C=np.array([2,0]); I=np.array([0,1])
def table(gw,kw,kap,yy,phi):
    t={'annulus interior':0*I,'NS wall':0*I,'R wall':gw*2*J+kw*I,'kappa1/zeta2':kap,'Y':yy,'phi map':phi}
    return t,sum(t.values())
tl,sl=table(4,0,J,C,np.array([-20,4]))
tf,sf=table(6,4,J+C//2,(6*C-4*I)//4,10*np.array([-3,1]))
for n,t,s in (('l vertex',tl,sl),('(A.27)',tf,sf)): print(n,{k:f'{x[0]:+d}l{x[1]:+d}pi' for k,x in t.items()},'SUM',s)
assert list(sl)==[0,-5] and list(sf)==[0,0]
print('all checks passed in %.0f s'%(time.time()-T0))
