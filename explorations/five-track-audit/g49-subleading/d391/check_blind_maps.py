"""Blind check of the zero-mode maps of a D(-1)-instanton in one dilaton/axion (task mapblind, D391).

Independent of check_pure_single_mark.py. Every number comes from disc correlators evaluated here.
Conventions: Agmon thesis App. A.1 (alpha'=1, doubling trick, psi~ -> -psi, S~ -> -i S), all fermionic
fields strictly anticommuting, so the picture changer acts as X[c e^-phi psi] = -(c sqrt2 i dX + .. + eta e^phi psi).
Two correlator engines: Pfaffians (class NS) and a covariant D_{5,1} lattice with explicit cocycles (expand/evalexp).
Runs in about three minutes.
"""
import numpy as np, itertools, functools
import scipy.linalg as sl

# ======== NS-sector Pfaffian engine
ETA=np.eye(10)
CACHE={}
def dot(a,b): return np.sum(a*b)
def kin(s,seed=0):
    r=np.random.default_rng(seed)
    def null():
        v=r.normal(size=10)+1j*r.normal(size=10)
        v[9]=np.sqrt(-np.sum(v[:9]**2)+0j); return v/2
    p=null();k=null(); k=k*(s/dot(p,k))
    def ell(p):
        q=null(); return q/dot(q,p)
    lp,lk=ell(p),ell(k)
    e=lambda p,l:(ETA-np.outer(l,p)-np.outer(p,l))/np.sqrt(8)
    return p,k,lp,lk,e(p,lp),e(k,lk)
def pairings(l):
    if not l: yield 1,[]; return
    a=l[0]
    for j in range(1,len(l)):
        for sg,r in pairings(l[1:j]+l[j+1:]): yield sg*(-1)**(j-1),[(a,l[j])]+r
def psicorr(pts,tens):
    "sum over Wick contractions; tens=[(idx tuple, tensor)], int idx = psi site, 'M' = free vector index"
    n=len(pts); tot=0
    for sg,pr in pairings(list(range(n))):
        lab={}; w=sg
        for c,(i,j) in enumerate(pr):
            lab[i]=lab[j]='abcdefgh'[c]; w=w/(pts[i]-pts[j])
        sub=[''.join(lab[i] if isinstance(i,int) else i for i in idx) for idx,t in tens]
        free='M' if any('M' in x for x in sub) else ''
        key=(tuple(sub),tuple(t.tobytes() for _,t in tens))
        v=CACHE.get(key)
        if v is None: v=CACHE[key]=np.einsum(','.join(sub)+'->'+free,*[t for _,t in tens],optimize='greedy')
        tot=tot+(np.asarray(w)[...,None]*v if free else w*v)
    return tot
def circ(z,r,N=12):
    t=2*np.pi*(np.arange(N)+.5)/N
    return z+r*np.exp(1j*t)
class NS:
    """two dilatons e(p) at i, e(k) at iy; boundary phi at x (optional); arrays via broadcasting"""
    def __init__(s,kn): s.p,s.k,s.lp,s.lk,s.ep,s.ek=kn; s.s=dot(s.p,s.k)
    def P(s,w,y):   # coefficients of p and k in i dX(w), times sqrt2
        return [(np.sqrt(2)*.5*(1/(w-1j)-1/(w+1j)),s.p),(np.sqrt(2)*.5*(1/(w-1j*y)-1/(w+1j*y)),s.k)]
    def corr(s,ops,y,dX=None):
        """ops: ordered list of ('E',w): PCO matter e^phi psi.sqrt2 i dX ; ('psi',q,z,tag) tag 'p0','p1','k0','k1' or 'M'
        dX=x inserts sqrt2 i dX^M(x). all composites e^{q phi}psi."""
        pts=[o[1] if o[0]=='E' else o[2] for o in ops]; q=[1 if o[0]=='E' else o[1] for o in ops]
        n=len(ops); pref=(-1)**(n*(n-1)//2)
        for i in range(n):
            for j in range(i+1,n): pref=pref*(pts[i]-pts[j])**(-q[i]*q[j])
        tag={o[3]:i for i,o in enumerate(ops) if o[0]=='psi'}
        base=[((tag['p0'],tag['p1']),s.ep)] if 'p0' in tag else []
        if 'k0' in tag: base.append(((tag['k0'],tag['k1']),s.ek))
        if 'M' in tag: base.append((('M',tag['M']),ETA))
        Es=[i for i,o in enumerate(ops) if o[0]=='E']
        tot=0
        items=Es+(['X'] if dX is not None else [])
        def rec(l,w,tens):
            nonlocal tot
            if not l:
                r=psicorr(pts,base+tens); w=np.asarray(w)
                tot=tot+(w[...,None]*r if np.ndim(r)>np.ndim(w) or r.shape[-1:]==(10,) else w*r); return
            a=l[0]; za=dX if a=='X' else pts[a]
            for c,v in s.P(za,y): rec(l[1:],w*c,tens+[((('M' if a=='X' else a),),v)])
            for j in range(1,len(l)):
                b=l[j]; zb=dX if b=='X' else pts[b]
                rec(l[1:j]+l[j+1:],w*1.0/(za-zb)**2,tens+[((('M' if a=='X' else a),('M' if b=='X' else b)),ETA)])  # 2*(1/2)
        rec(items,1.0,[])
        pr=np.asarray(pref)
        return (pr[...,None]*tot if np.ndim(tot) and np.shape(tot)[-1]==10 else pr*tot)
    def kn(s,y): return ((1-y)/(1+y))**s.s
def ccc(a,b,c): return (a-b)*(a-c)*(b-c)
def glog(a,b,n=60,pan=8):
    "nodes on (a,b) in log variable"
    t,w=np.polynomial.legendre.leggauss(n); X=[];W=[]
    ed=np.linspace(np.log(a),np.log(b),pan+1)
    for l,h in zip(ed[:-1],ed[1:]):
        u=(h-l)/2*t+(h+l)/2; X.append(np.exp(u)); W.append(np.exp(u)*w*(h-l)/2)
    return np.concatenate(X),np.concatenate(W)
# CC amplitude
def A2_int(N,y,s1=1,s2=1,u1=None,Nc=12):
    "integrand <B_y V1' V2'>, PCO on side s1/s2 (+1 hol), or generic point u1 for the first"
    i=1j
    b=-4*(1-y**2)
    w2=circ(s2*i*y,.3*np.minimum(y,1-y),Nc) if np.ndim(y)==0 else (s2*i*y+.3*np.minimum(y,1-y)*np.exp(2j*np.pi*(np.arange(Nc)+.5)/Nc)[:,None])
    w1=s1*i+.3*np.minimum(1,1-y)*np.exp(2j*np.pi*(np.arange(Nc)+.5)/Nc)[:,None,None]
    if u1 is not None: w1=np.array([u1])[:,None,None]
    r=N.corr([('E',w1),('psi',-1,i,'p0'),('psi',-1,-i,'p1'),('E',w2),('psi',-1,i*y,'k0'),('psi',-1,-i*y,'k1')],y)
    r=r.mean(axis=(0,1))    # e -> -e twice = +
    return b*r*N.kn(y)

# ======== phi sector, two dilatons
r2=np.sqrt(2)
def cir(z,r,N,ax):  # averaging circle; z array shape (ny,nx)->add axis
    t=np.exp(2j*np.pi*(np.arange(N)+.5)/N).reshape((-1,)+(1,)*ax); return z+r*t
def bulk_D1(N,y,x,s1=1,s2=1,Nc=4):
    """phi in -1 picture (c removed), dilaton1 (0,0), dilaton2 raised at side s2.  y,x broadcastable arrays; returns [...,10]"""
    i=1j; r=.01*np.minimum(np.minimum(y,1-y),1)
    a=cir(i,r,Nc,y.ndim); b=cir(-i,r,Nc,y.ndim+1); c=cir(s2*i*y,r,Nc,y.ndim+2)
    ops=[('psi',-1,x,'M'),('E',a),('psi',-1,i,'p0'),('E',b),('psi',-1,-i,'p1'),('E',c),('psi',-1,i*y,'k0'),('psi',-1,-i*y,'k1')]
    v=N.corr(ops,y); v=v.mean(axis=(0,1,2))
    return (-4*(1-y**2)*N.kn(y))[...,None]*v
def VI(N,y,x,xto,s1=1,s2=1,Nc=4,xfrom=None):
    """< [xi(xto)-xi(x)] e^{-phi}psi^M(x) V1'(s1) V2'(s2) >"""
    i=1j; r=.01*np.minimum(np.minimum(y,1-y),1); tot=0
    xfrom=x if xfrom is None else xfrom
    dxi=lambda e:1/(xto-e)-1/(xfrom-e)
    # eta from V1, matter from V2
    e=s1*i; oth=-s1*i
    gh=(-1 if s1>0 else 1)*dxi(e)*ccc(oth,i*y,-i*y)
    c=cir(s2*i*y,r,Nc,y.ndim)
    ops=[('psi',-1,x,'M'),('psi',s1,i,'p0'),('psi',-s1,-i,'p1'),('E',c),('psi',-1,i*y,'k0'),('psi',-1,-i*y,'k1')]
    tot=tot+(gh*N.kn(y))[...,None]*N.corr(ops,y).mean(axis=0)
    # eta from V2
    e=s2*i*y; oth=-s2*i*y
    gh=(-1 if s2>0 else 1)*dxi(e)*ccc(i,-i,oth)
    c=cir(s1*i,r,Nc,y.ndim)
    ops=[('psi',-1,x,'M'),('E',c),('psi',-1,i,'p0'),('psi',-1,-i,'p1'),('psi',s2,i*y,'k0'),('psi',-s2,-i*y,'k1')]
    tot=tot+(gh*N.kn(y))[...,None]*N.corr(ops,y).mean(axis=0)
    return tot
def xgrid(y0,n=10,lo=None,hi=None):
    "nodes on real line, log panels about both scales y0 and 1"
    lo=y0*1e-5 if lo is None else lo; hi=1e5 if hi is None else hi
    X,W=glog(lo,hi,n,max(4,int(np.log(hi/lo)/1.6)))
    return np.concatenate([-X[::-1],X]),np.concatenate([W[::-1],W])

# ======== kappa^1 vertices, two dilatons
def A_Ck(e,side):  # <V' kappa(0)>, raw e_{mu nu} normalisation
    return -side*np.trace(e)
def one(e,p,ops,x):
    """ matter+phi correlator with ONE dilaton (p) at i,-i ; ops as in NS.corr plus ('q',charge,z) pure exponentials"""
    pts=[o[1] if o[0]=='E' else o[2] for o in ops]; q=[1 if o[0]=='E' else o[1] for o in ops]
    odd=[i for i,o in enumerate(ops) if o[0]!='q']; n=len(odd); pref=(-1)**(n*(n-1)//2)
    for i in range(len(ops)):
        for j in range(i+1,len(ops)): pref=pref*(pts[i]-pts[j])**(-q[i]*q[j])
    idx={i:c for c,i in enumerate(odd)}; pp=[pts[i] for i in odd]
    tag={o[3]:idx[i] for i,o in enumerate(ops) if o[0]=='psi'}
    base=[((tag['p0'],tag['p1']),e),(('M',tag['M']),ETA)]
    E=[i for i,o in enumerate(ops) if o[0]=='E']; assert len(E)==1
    w=pts[E[0]]; c=r2*.5*(1/(w-1j)-1/(w+1j))
    return np.asarray(pref*c)[...,None]*psicorr(pp,base+[((idx[E[0]],),p)])
def coo(e,p,x,Nc=4):
    "integrand <kappa(0) e^{-phi}psi^M(x) V''(i,-i)>"
    r=.01
    # eta hol, E antihol
    a=cir(-1j,r,Nc,x.ndim)
    h=-1*one(e,p,[('q',-2,0.),('psi',-1,x,'M'),('psi',1,1j,'p0'),('E',a),('psi',-1,-1j,'p1')],x).mean(axis=0)
    a=cir(1j,r,Nc,x.ndim)
    b=+1*one(e,p,[('q',-2,0.),('psi',-1,x,'M'),('E',a),('psi',-1,1j,'p0'),('psi',1,-1j,'p1')],x).mean(axis=0)
    return h+b
def A_Ckphi(e,p,lam=1e4):
    x,w=xgrid(1/lam,10,1/lam,lam)   # symmetric about 0 and infinity
    return np.einsum('x,xm->m',w,coo(e,p,x))
def VIb(N,y,x,s1,Nc=4):
    """C1 PCO moved s1 i -> -s1 i while C2 has both: <[xi(-s1 i)-xi(s1 i)] e^{-phi}psi(x) V1 V2''>"""
    i=1j; r=.01*np.minimum(y,1); tot=0
    dxi=lambda e:1/(-s1*1j-e)-1/(s1*1j-e)
    for side in (1,-1):
        e=side*i*y; gh=(-1 if side>0 else 1)*dxi(e)*ccc(i,-i,-e); c=cir(-e,r,Nc,y.ndim)
        ops=[('psi',-1,x,'M'),('psi',-1,i,'p0'),('psi',-1,-i,'p1')]
        ops+= [('psi',1,i*y,'k0'),('E',c),('psi',-1,-i*y,'k1')] if side>0 else [('E',c),('psi',-1,i*y,'k0'),('psi',1,-i*y,'k1')]
        tot=tot+(gh*N.kn(y))[...,None]*N.corr(ops,y).mean(axis=0)
    return tot

# ======== wall terms
def W1(N,L,s1,s2):
    y0=L**-2; f=lambda x:np.full_like(x,y0)
    x,w=xgrid(y0,14,y0*1e-5,1/L); a=-np.einsum('x,xm->m',w,VI(N,f(x),x,-s2*1j*y0,s1,s2))
    x,w=xgrid(y0,14,1/L,1e6);   b=-np.einsum('x,xm->m',w,VI(N,f(x),x,-s1*1j,s1,s2))
    return a,b
def fit(v,vecs): 
    M=np.array(vecs).T; c,res,_,_=np.linalg.lstsq(M,v,rcond=None); return c,np.abs(M@c-v).max()
def A_Cphi(e,p,side):
    a=cir(side*1j,.01,4,0); x=np.array(0.)
    ops=[('E',a),('psi',-1,1j,'p0'),('psi',-1,-1j,'p1')] if side>0 else [('psi',-1,1j,'p0'),('E',a),('psi',-1,-1j,'p1')]
    return -2j*one(e,p,ops+[('psi',-1,x,'M')],x).mean(axis=0)

# ======== covariant lattice engine
"""Covariant-lattice correlators for e^{q phi}x(1,psi,S): lattice D_{5,1}+spinor, explicit cocycles."""
G=np.diag([1,1,1,1,1,-1.])
r=np.zeros((6,6)); 
for i in range(5): r[i,i]=1; r[i,i+1]=-1
r[5,4]=1; r[5,5]=1
sp=np.array([.5]*5+[-.5])
B=np.array([sp]+[r[i] for i in range(1,6)])
Binv=np.linalg.inv(B)
def co(v):
    m=np.asarray(v)@Binv; mi=np.rint(m).astype(int); assert np.allclose(m,mi),v; return mi
g=np.rint(B@G@B.T).astype(int); n2=np.diag(g)
Mcc=np.tril((g+np.outer(n2,n2))%2,-1)
def ip(v,w): return int(round(v[:5]@w[:5]-v[5]*w[5]))
def eps(v,w): return (-1)**int(co(v)@Mcc@co(w)%2)
def ev(a,s,q): v=np.zeros(6); v[a]=s; v[5]=q; return v
# psi components: e^{q phi}psi^{(a,s)} = PS[q][(a,s)] * V ; q=-1,+1
tsg={-1:{},1:{}}
for a in range(5):
    tsg[-1][(a,1)]=1
    tsg[-1][(a,-1)]=-1*eps(ev(a,1,-1),ev(a,-1,-1))
for a in range(5):
    for s in (1,-1):
        # e^{phi}psi^v(z) e^{-phi}psi^{-v}(w) -> -1
        tsg[1][(a,s)]=-1*tsg[-1][(a,-s)]*eps(ev(a,s,1),ev(a,-s,-1))
# e^{2phi}: e^{2phi}(z)e^{-phi}psi^v(w)=z^2 e^{phi}psi^v
_s={tsg[-1][(a,s)]*eps(ev(a,0,2),ev(a,s,-1))*tsg[1][(a,s)] for a in range(5) for s in (1,-1)}
assert len(_s)==1; S2=_s.pop()
SPUP=[np.array([.5*x for x in c]) for c in itertools.product([1,-1],repeat=5) if np.prod(c)==1]   # S^alpha, with e^{-phi/2}
SPDN=[np.array([.5*x for x in c]) for c in itertools.product([1,-1],repeat=5) if np.prod(c)==-1]
def psi_ops(q,vec):
    out=[]
    for a in range(5):
        for s in (1,-1):
            c=(vec[2*a]-1j*s*vec[2*a+1])/np.sqrt(2)
            if abs(c)>1e-14: out.append((c*tsg[q][(a,s)],ev(a,s,q)))
    return out
def S_ops(pol,tol=1e-14):  # e^{-phi/2} S^alpha pol_alpha
    return [(pol[i],np.append(v,-.5)) for i,v in enumerate(SPUP) if abs(pol[i])>tol]
def qop(q): return [(S2 if q==2 else 1.,np.array([0,0,0,0,0,q*1.]))]
def expand(oplists,joint=()):
    """enumerate neutral combos. oplists: list (ordered) of op lists [(coef,vec)] ; joint entries couple several slots:
    handled by caller. returns dict {exponent tuple: coef}"""
    tgt=np.array([0,0,0,0,0,-2.]); res={}
    n=len(oplists)
    def rec(i,coef,vs,tot):
        if i==n:
            if np.allclose(tot,tgt):
                e=[];sg=1
                for a in range(n):
                    for b in range(a+1,n): e.append(ip(vs[a],vs[b])); sg*=eps(vs[a],vs[b])
                e=tuple(e); res[e]=res.get(e,0)+coef*sg
            return
        for c,v in oplists[i]: rec(i+1,coef*c,vs+[v],tot+v)
    rec(0,1.0,[],np.zeros(6)); return {k:v for k,v in res.items() if abs(v)>1e-13}
def evalexp(d,pts):
    n=len(pts); prs=[(a,b) for a in range(n) for b in range(a+1,n)]; tot=0
    for e,c in d.items():
        t=c
        for (a,b),p in zip(prs,e):
            if p: t=t*(pts[a]-pts[b])**p
        tot=tot+t
    return tot+0*sum(pts)
E10=np.eye(10)
# gamma^{mu alpha beta} from <e^-phi psi^mu(z1) S^a(z2) S^b(z3)> = - gamma/(sqrt2 z12 z13 z23)
gup=np.zeros((10,16,16),complex)
for m in range(10):
    for a in range(16):
        for b in range(16):
            d=expand([psi_ops(-1,E10[m]),[(1.,np.append(SPUP[a],-.5))],[(1.,np.append(SPUP[b],-.5))]])
            if d:
                z=(.3,1.1,2.7); gup[m,a,b]=-np.sqrt(2)*evalexp(d,z)*(z[0]-z[1])*(z[0]-z[2])*(z[1]-z[2])
glo=np.array([np.linalg.inv(gup[m]) for m in range(10)])
def chk():
    e=0
    for m in range(10):
        for n in range(10):
            e=max(e,abs(gup[m]@glo[n]+gup[n]@glo[m]-2*(m==n)*np.eye(16)).max(),abs(glo[m]@gup[n]+glo[n]@gup[m]-2*(m==n)*np.eye(16)).max())
    sy=abs(gup-gup.transpose(0,2,1)).max(); return e,sy
def up(v): return np.einsum('m,mab->ab',v,gup)
def lo(v): return np.einsum('m,mab->ab',v,glo)

# ======== phi sector, axion and dilaton
r2=np.sqrt(2)
def vp(a): v=np.zeros(10,complex); v[2*a-2]=1/r2; v[2*a-1]=1j/r2; return v
def vm(a): return vp(a).conj()
def kin2(s,a=.7,b=.4,c=.3):
    p=vp(1); k=s*vm(1)+vp(2); lp=vm(1)+a*vp(2)+b*vp(3); lk=vm(2)+c*vp(4)
    assert abs(dot(p,p))+abs(dot(k,k))+abs(dot(lp,lp))+abs(dot(lk,lk))+abs(dot(lp,p)-1)+abs(dot(lk,k)-1)<1e-12
    e=lambda p,l:(np.eye(10)-np.outer(l,p)-np.outer(p,l))/np.sqrt(8)
    return p,k,lp,lk,e(p,lp),e(k,lk)
def add(d,f):
    for k_,v in f.items(): d[k_]=d.get(k_,0)+v
def multi(build):  # sum dictionaries
    d={}
    for L in build: add(d,expand(L))
    return d
TEST=[vm(1),vp(1),vm(2),vp(2),vm(3),vm(4)]  # test polarisations t.M
class AxDil:
    def __init__(s,kn):
        s.p,s.k,s.lp,s.lk,s.ep,s.ek=kn; s.s=dot(s.p,s.k)
        s.f=-lo(s.p)/np.sqrt(32)
        I=np.eye(16); E=np.eye(10)
        # VI matter: psi^t(x)(-1) S(i) S(-i) psi(q) psi(-q)
        s.VIm={}
        for s2 in (1,-1):
            s.VIm[s2]=[multi([[psi_ops(-1,t),S_ops(I[a]),S_ops(s.f[a]),psi_ops(s2,E[m]),psi_ops(-s2,s.ek[m])] for a in range(16) if np.any(s.f[a]) for m in range(10)]) for t in TEST]
        # COO axion: kappa(0) psi^t(x) e^{2phi}(w) S(i) S(-i)
        s.cm=[multi([[qop(-2),psi_ops(-1,t),qop(2),S_ops(I[a]),S_ops(s.f[a])] for a in range(16) if np.any(s.f[a])]) for t in TEST]
        s.cphi=[multi([[psi_ops(-1,t),S_ops(I[a]),S_ops(s.f[a])] for a in range(16) if np.any(s.f[a])]) for t in TEST]
    def kn(s,y): return ((1-y)/(1+y))**s.s
    def VI(s,y,x,xto,s2):
        e=s2*1j*y; gh=(-1 if s2>0 else 1)*((1/(xto-e))-1/(x-e))*ccc(1j,-1j,-e)
        pre=(-1j)*(-1)*gh*s.kn(y)
        return np.array([pre*evalexp(d,[x,1j,-1j,1j*y,-1j*y]) for d in s.VIm[s2]])
    def coo(s,x,tau,N=8):
        """<kappa(0) e^-phi psi(x) X(w->tau i) V_ax>; X_b = 2 b e^{2phi} d eta + d(b e^{2phi}) eta"""
        out=0
        t=np.exp(2j*np.pi*(np.arange(N)+.5)/N)
        for c1 in t:
            w=tau*1j+.05*c1
            def Gf(w1,w2):
                # ghosts: cdc(0) dxi(0) [b(w1) eta(w2)] c(i)c(-i): move: (b eta) even -> cdc b dxi.. sign: dxi b = -b dxi
                # cdc b c c * (-1) * dxi(0) eta(w2);  dxi(0)eta(w2) = -1/(0-w2)^2
                # <c dc(0) b(w1) c(i)c(-i)> = <c dc(0) c(i) c(-i) b(w1)>  (b passes two c's)
                h=1e-3 
                def four(z): # c(0)c(z)c(i)c(-i) b(w1)
                    Z=[0,z,1j,-1j]; pr=1
                    for i in range(4):
                        for j in range(i+1,4): pr=pr*(Z[i]-Z[j])
                        pr=pr/(Z[i]-w1)
                    return pr
                th=np.exp(2j*np.pi*np.arange(8)/8)
                dc=sum(four(.05*u)/(.05*u) for u in th)/8
                return dc*(-1)*(-1/w2**2)*np.array([evalexp(d,[0.,x,w1,1j,-1j]) for d in s.cm])
            d2=sum(Gf(w,w+.03*u)/(.03*u) for u in t)/N
            d1=sum(Gf(w+.03*u,w)/(.03*u) for u in t)/N
            out=out+(2*d2+d1)
        return -1j*out/N
def A_axkphi(A,tau,lam=1e4):
    x,w=xgrid(1/lam,10,1/lam,lam); return (A.coo(x,tau)*w).sum(axis=-1)
def fitv(v,kn):
    p,k,lp,lk,ep,ek=kn; M=np.array([[dot(t,u) for u in (p,k,ep@k,ek@p)] for t in TEST])
    c,_,rk,_=np.linalg.lstsq(M,v,rcond=None); return c,abs(M@c-v).max(),rk

# ======== theta sector kinematics
"""theta sector: <theta(x) a(p; i) Lambda(k; iy)>, a = dilaton/axion, Lambda=NSR or RNS with u_mu = gamma_mu lam - k_mu l_k-slash lam"""
import scipy.linalg as sl
def kin3(s,a=.6,b=.4,c=.3,d=.8):
    p=vp(1); k=s*vm(1)+vp(2); lp=vm(1)+a*vm(2)+b*vp(3); lk=vm(2)+c*vp(4)+d*vm(1)
    assert abs(dot(p,p))+abs(dot(k,k))+abs(dot(lp,lp))+abs(dot(lk,lk))+abs(dot(lp,p)-1)+abs(dot(lk,k)-1)<1e-12
    e=lambda p,l:(np.eye(10)-np.outer(l,p)-np.outer(p,l))/np.sqrt(8)
    return p,k,lp,lk,e(p,lp),e(k,lk)
class Th:
    def __init__(s,kn,pairs=None,thetas=None,gauge=1.0):
        s.kn_=kn; s.p,s.k,s.lp,s.lk,s.ep,s.ek=kn; s.s=dot(s.p,s.k); s.f=-lo(s.p)/np.sqrt(32)
        ns_=sl.null_space(lo(s.k))
        # sparse basis of the null space by row reduction
        M=ns_.T.copy(); r_=0
        for c in range(16):
            piv=r_+np.argmax(abs(M[r_:,c])) if r_<8 else None
            if piv is None or abs(M[piv,c])<1e-9: continue
            M[[r_,piv]]=M[[piv,r_]]; M[r_]/=M[r_,c]
            for j in range(8):
                if j!=r_: M[j]-=M[j,c]*M[r_]
            r_+=1
        M[abs(M)<1e-12]=0; s.lams=M
        s.u=[np.array([glo[m]@l-gauge*s.k[m]*(lo(s.lk)@l) for m in range(10)]) for l in s.lams]
        if gauge==1: assert max(abs(np.einsum('m,ma->a',s.k,u)).max()+abs(np.einsum('ab,mb->ma',up(s.k),u)).max() for u in s.u)<1e-10
        s.I16=np.eye(16); s.E10=np.eye(10); s.cache={}
        s.pairs=pairs
    # --- operator factors
    def ups(s,u,q):  # list of joint (psi part, S part) from u_{mu a}
        out=[]
        for a in range(16):
            v=u[:,a]
            if np.any(abs(v)>1e-13): out.append((psi_ops(q,v),S_ops(s.I16[a])))
        return out
    def eps_(s,e,q1,q2):
        return [(psi_ops(q1,V),psi_ops(q2,W)) for V,W in s.edec(e)]
    def edec(s,e):
        p,l=(s.p,s.lp) if e is s.ep else (s.k,s.lk)
        return [(vp(a)/8**.25,vm(a)/8**.25) for a in range(1,6)]+[(vm(a)/8**.25,vp(a)/8**.25) for a in range(1,6)]+[(-l/8**.25,p/8**.25),(-p/8**.25,l/8**.25)]

# ======== theta sector correlators
SPIDX={tuple((2*v).astype(int)):i for i,v in enumerate(SPUP)}
TGT=np.array([0,0,0,0,0,-2.])
def expand_th(slots,ipos):
    """slots: list of oplists, slots[ipos]=None is theta. returns {(ith,exps):coef}"""
    n=len(slots); order=[i for i in range(n) if i!=ipos]; res={}
    def rec(j,coef,vs,tot):
        if j==len(order):
            w=TGT-tot
            if abs(w[5]+.5)>1e-9: return
            t=tuple(np.rint(2*w[:5]).astype(int)); i=SPIDX.get(t)
            if i is None: return
            v=[None]*n
            for a,b in zip(order,vs): v[a]=b
            v[ipos]=w; e=[];sg=1
            for a in range(n):
                for b in range(a+1,n): e.append(ip(v[a],v[b])); sg*=eps(v[a],v[b])
            key=(i,tuple(e)); res[key]=res.get(key,0)+coef*sg; return
        for c,v in slots[order[j]]: rec(j+1,coef*c,vs+[v],tot+v)
    rec(0,1.,[],np.zeros(6)); return res
# memoised ip/eps for speed
import functools
_ip,_eps=ip,eps
@functools.lru_cache(None)
def _c(tv,tw): v,w=np.array(tv),np.array(tw); return _ip(v,w),_eps(v,w)
def ip(v,w): return _c(tuple(v),tuple(w))[0]
def eps(v,w): return _c(tuple(v),tuple(w))[1]
def mk(T,pre,Afac,Lfac,post=()):
    """pre/post: fixed oplists; Afac: list of lists of oplists (alternatives) for a; Lfac(u). 'E' markers expanded.
    returns per lambda: {assign:{(ith,exps):coef}}"""
    out=[]
    for u in T.u:
        D={}
        for A in Afac:
            for L in Lfac(u):
                sl_=list(pre)+list(A)+list(L)
                Ei=[i for i,o in enumerate(sl_) if isinstance(o,str)]
                ith=[i for i,o in enumerate(sl_) if o is None][0]
                def doit(assign,sub):
                    s2=list(sl_)
                    for i,o in sub.items(): s2[i]=o
                    d=D.setdefault(assign,{})
                    for k_,v in expand_th(s2,ith).items(): d[k_]=d.get(k_,0)+v
                for ch in itertools.product('pk',repeat=len(Ei)):
                    doit(ch,{i:psi_ops(1,T.p if c=='p' else T.k) for i,c in zip(Ei,ch)})
                if len(Ei)==2:
                    for a in range(1,6):
                        doit(('c','c'),{Ei[0]:psi_ops(1,vp(a)),Ei[1]:psi_ops(1,vm(a))}); doit(('c','c'),{Ei[0]:psi_ops(1,vm(a)),Ei[1]:psi_ops(1,vp(a))})
        out.append({a:{k_:v for k_,v in d.items() if abs(v)>1e-12} for a,d in D.items()})
    return out
def Pc(c,w,y): return r2*.5*(1/(w-1j)-1/(w+1j)) if c=='p' else r2*.5*(1/(w-1j*y)-1/(w+1j*y))
def evalT(tab,pts,Epos,y):
    """-> array [ith, ...]"""
    n=len(pts); prs=[(a,b) for a in range(n) for b in range(a+1,n)]; shape=np.broadcast(*pts).shape
    dif={}
    def D(a,b,p):
        key=(a,b,p)
        if key not in dif:
            z=pts[a]-pts[b]; r_=z
            for _ in range(abs(p)-1): r_=r_*z
            dif[key]=r_ if p>0 else 1/r_
        return dif[key]
    out=np.zeros((16,)+shape,complex)
    for asg,d in tab.items():
        if not d: continue
        if asg==('c','c'): w=1/(pts[Epos[0]]-pts[Epos[1]])**2
        else:
            w=1.
            for c,e in zip(asg,Epos): w=w*Pc(c,pts[e],y)
        # group by exps
        g={}
        for (i,e),c in d.items(): g.setdefault(e,[]).append((i,c))
        for e,l in g.items():
            t=w
            for (a,b),p in zip(prs,e):
                if p: t=t*D(a,b,p)
            for i,c in l: out[i]+=c*t
    return out
def cm(z,y,ax,N=4,r=.01):  # averaging circle with axis prepended
    t=np.exp(2j*np.pi*(np.arange(N)+.5)/N).reshape((N,)+(1,)*ax); return z+r*np.minimum(np.minimum(y,1-y),1)*t
class Sec:
    """all building blocks for one kinematic point; L in ('NSR','RNS')"""
    def __init__(s,T): s.T=T; s.tb={}
    def Lam(s,kind,mode):
        T=s.T
        if kind=='NSR':
            f={'N':lambda u:[['E',a,b] for a,b in T.ups(u,-1)],     # E near iy on psi
               'n':lambda u:[[a,b] for a,b in T.ups(u,-1)],          # unraised
               'e':lambda u:[[a,b] for a,b in T.ups(u,1)]}[mode]     # eta e^phi psi
        else:
            f={'N':lambda u:[['E',b,a] for a,b in T.ups(u,-1)],
               'n':lambda u:[[b,a] for a,b in T.ups(u,-1)],
               'e':lambda u:[[b,a] for a,b in T.ups(u,1)]}[mode]
        return f
    def dil(s,mode):
        T=s.T
        if mode=='E': return [['E',a,b] for a,b in T.eps_(T.ep,-1,-1)]
        if mode=='n': return [[a,b] for a,b in T.eps_(T.ep,-1,-1)]
        if mode=='e+': return [[a,b] for a,b in T.eps_(T.ep,1,-1)]
        if mode=='e-': return [[a,b] for a,b in T.eps_(T.ep,-1,1)]
    def axi(s): return [[S_ops(s.T.I16[a]),S_ops(s.T.f[a])] for a in range(16) if np.any(abs(s.T.f[a])>1e-13)]
    def tab(s,key,pre,A,L):
        if key not in s.tb: s.tb[key]=mk(s.T,pre,A,L)
        return s.tb[key]
    fac={'NSR':-1j,'RNS':-1.}
    def kn(s,y): return ((1-y)/(1+y))**s.T.s
    def bulk(s,a,kind,y,x,sd=1,Rside=False):
        """a='d','x'. Lambda PCO on NS side (or R side).  returns [il,ith,x] ; y scalar"""
        z1=1j*y; zN=(1 if kind=='NSR' else -1)*1j*y
        if Rside: zN=-zN
        g=-4*(1-y*y)*s.kn(y)*s.fac[kind]
        res=[]
        if a=='d':
            tb=s.tab(('bd',kind),[None],s.dil('E'),s.Lam(kind,'N'))
            pts=[x,cm(sd*1j,y,1),1j,-1j,cm(zN,y,2),z1,-z1]; Ep=[1,4]; g=g*(-1); av=(1,2)
        else:
            tb=s.tab(('bx',kind),[None],s.axi(),s.Lam(kind,'N'))
            pts=[x,1j,-1j,cm(zN,y,1),z1,-z1]; Ep=[3]; g=g*(-1j); av=(1,)
        return np.array([g*evalT(t,pts,Ep,y).mean(axis=av) for t in tb])
    def VIL(s,kind,y,x,zf,zt,sd=1):
        "Lambda's PCO moves zf->zt, dilaton raised at side sd:  -<[xi(zt)-xi(zf)] (B theta) dil' Lambda>, x integrand"
        e=sd*1j; gh=-sd*(1/(zt-e)-1/(zf-e))*ccc(-sd*1j,1j*y,-1j*y)
        tb=s.tab(('vL',kind,sd),[None],s.dil('e+' if sd>0 else 'e-'),s.Lam(kind,'n'))
        pts=[x,1j,-1j,1j*y,-1j*y]
        return np.array([-(-1)*s.fac[kind]*gh*s.kn(y)*evalT(t,pts,[],y) for t in tb])
    def VId(s,kind,y,x,zf,zt):
        "dilaton's PCO moves zf->zt, Lambda raised on NS side"
        sg=1 if kind=='NSR' else -1; e=sg*1j*y; gh=-sg*(1/(zt-e)-1/(zf-e))*ccc(1j,-1j,-e)
        tb=s.tab(('vd',kind),[None],s.dil('n'),s.Lam(kind,'e'))
        pts=[x,1j,-1j,1j*y,-1j*y]
        return np.array([-(-1)*s.fac[kind]*gh*s.kn(y)*evalT(t,pts,[],y) for t in tb])
    def CO(s,kind):
        tb=s.tab(('co',kind),[None],[[]],s.Lam(kind,'n'))
        x=np.array([0.]); return np.array([s.fac[kind]*2j*evalT(t,[x,1j,-1j],[],0.5)[:,0] for t in tb])
    def COOk(s,kind,x):
        "<kappa(0) (B theta)(x) Lambda'(i)> NS side raised"
        sg=-1 if kind=='NSR' else 1
        tb=s.tab(('ck',kind),[qop(-2),None],[[]],s.Lam(kind,'e'))
        return np.array([sg*s.fac[kind]*evalT(t,[0.*x,x,1j,-1j],[],.5) for t in tb])
def structs(T):
    a=lambda v,w: up(v)@lo(w)
    S=[np.eye(16,dtype=complex),a(T.lp,T.p),a(T.lk,T.p),a(T.lk,T.lp),a(T.lk,T.p)@a(T.lp,T.lk)]
    return S
def fitM(T,M,n=4):
    """M[il,ith] = theta . struct . lam"""
    S=structs(T)[:n]; A=np.array([np.array([st@l for l in T.lams]).ravel() for st in S]).T
    c,_,rk,_=np.linalg.lstsq(A,M.ravel(),rcond=None); return c,abs(A@c-M.ravel()).max(),rk

# ======== theta helpers
np.set_printoptions(precision=5,suppress=True,linewidth=190)
def bulkint(S,a,kd,y0,sd=1,Rs=False,ny=10,pan=None,nx=8,N=4):
    Y,W=glog(y0,1,ny,pan or max(3,int(np.log(1/y0)/1.6))); tot=0
    for y,w in zip(Y,W):
        x,wx=xgrid(y,nx); tot=tot+w*(S.bulk(a,kd,y,x,sd,Rs)*wx).sum(-1)
    return tot
def A2dd(T,y0):
    s=T.s; y,w=glog(y0,1,30,20); I=s*np.sum(w*(1+y*y)*(1-y)**(s-1)/(y*(1+y)**(s+1)))
    return 8*I-2*r2*(T.k@T.ep@T.k+T.p@T.ek@T.p)/s
def CK(sd): return -sd*2*r2

# ======== 
def setup(s,nl=3,**k):
    T=Th(kin3(s,**k)); T.u=T.u[:nl]+T.u[4:6]; T.lams=np.concatenate([T.lams[:nl],T.lams[4:6]]); return T,Sec(T)
def xr(y0,lo,hi,n=12): return xgrid(y0,n,lo,hi)
c_={'NSR':1.,'RNS':-1j}

# ======== kappa^1 with X on the spin-field side
X=-8*r2*1j
def hx(T,v): return -fitM(T,v)[0]/X
def COOkX(S,kind,x,wc,N=8,r=.05):
    "<kappa(0)(B theta)(x) X(w->wc) Lambda(i)> with the b e^{2phi} eta part of X, averaged on a circle about wc"
    tb=S.tab(('ckX',kind),[qop(-2),None,qop(2)],[[]],S.Lam(kind,'n'))
    t=np.exp(2j*np.pi*(np.arange(N)+.5)/N); th=np.exp(2j*np.pi*np.arange(8)/8); out=0
    def gh(w1,w2):
        def four(z):
            Z=[0,z,1j,-1j]; pr=1
            for i in range(4):
                for j in range(i+1,4): pr=pr*(Z[i]-Z[j])
                pr=pr/(Z[i]-w1)
            return pr
        return sum(four(.05*u)/(.05*u) for u in th)/8*(1/w2**2)
    for c1 in t:
        w=wc+r*c1
        F=lambda w1,w2: gh(w1,w2)*np.array([evalT(tt,[0.*x,x,0*x+w1,1j,-1j],[],.5) for tt in tb])
        out=out+2*sum(F(w,w+.02*u)/(.02*u) for u in t)/N+sum(F(w+.02*u,w)/(.02*u) for u in t)/N
    return S.fac[kind]*out/N

# ======== checks
FAIL=[]
def ok(name,val,want,tol):
    e=float(np.max(np.abs(np.asarray(val)-np.asarray(want)))); good=e<tol
    if not good: FAIL.append(name)
    print(('PASS ' if good else 'FAIL ')+name+'  (err %.1e, tol %.0e)'%(e,tol),flush=True)
def rich(f,L):  # f known up to O(1/L), O(1/L^2): three-point extrapolation from L, 2L, 4L
    a,b,c=f(L),f(2*L),f(4*L); return ((4*(2*c-b)-(2*b-a)))/3
def rich2(f,L): # only O(1/L^2) present
    return (4*f(2*L)-f(L))/3
pi=np.pi
def main():
    # ---- engines
    ok('Clifford algebra from cocycles',chk()[0],0,1e-12)
    rng=np.random.default_rng(0); z=[.1,.9,1.7+.3j,3.1]; zz=lambda i,j:z[i-1]-z[j-1]; pol=rng.normal(size=(4,16))
    Gm=lambda i,j: np.einsum('a,mab,b->m',pol[i-1],gup,pol[j-1])
    R=-(Gm(1,2)@Gm(3,4))/(2*zz(1,2)*zz(2,3)*zz(2,4)*zz(3,4))+(Gm(1,3)@Gm(2,4))/(2*zz(1,3)*zz(3,2)*zz(3,4)*zz(2,4))-(Gm(1,4)@Gm(2,3))/(2*zz(1,4)*zz(4,2)*zz(4,3)*zz(2,3))
    ok('four-spin-field correlator = thesis (A.53)',evalexp(expand([S_ops(q) for q in pol]),z),R,1e-10)
    # ---- two-point amplitude: kappa^1 exchange removes the PCO-side dependence
    kn_=kin(3.,1); N=NS(kn_); p,k,lp,lk,ep,ek=kn_; S=N.s
    def a2(L,s1,s2):
        y,w=glog(L**-2.,1,40,14); I=S*np.sum(w*(1+y**2)*(1-y)**(S-1)/(y*(1+y)**(S+1)))
        ref=-4*(I-(k@ep@k+p@ek@p)/r2/S)
        return np.sum(w*A2_int(N,y,s1,s2))+.5*A_Ck(ep,s1)*A_Ck(ek,s2)-ref
    for s1,s2 in ((1,1),(1,-1)): ok('dilaton-dilaton 2-pt incl. kappa^1, sides %d %d'%(s1,s2),a2(200,s1,s2),0,5e-3)
    # ---- phi sector, dilaton-dilaton
    y0=.04; y,w=glog(y0,1,10,3)
    for s1,s2 in ((1,1),(1,-1)):
        Tt=-r2*pi*1j*(p+k)*np.sum(w*A2_int(N,y,s1,s2)); D=0
        for yy,ww in zip(y,w):
            x,wx=xgrid(yy,8); D=D+ww*np.einsum('x,xm->m',wx,bulk_D1(N,np.full_like(x,yy),x,s1,s2))
        x,wx=xgrid(y0,10); V=np.einsum('x,xm->m',wx,VI(N,np.full_like(x,y0),x,-s1*1j,s1,s2))
        ok('phi: bulk with PCO on phi minus bulk with PCO on dilaton = vertical integral, sides %d %d'%(s1,s2),(Tt-D)/V,1,3e-4)
    ok('phi: dilaton kappa^1 phi vertex vanishes',A_Ckphi(ek,k),0,1e-8)
    ok('phi: dilaton phi amplitude = -2 p',A_Cphi(ep,p,1)/p,-2,1e-6)
    vec=[p,k,ep@k,ek@p]
    for s1,s2 in ((1,1),(1,-1),(-1,-1)):
        def f(L):
            a,b=W1(N,L,s1,s2); c=fit(a+b,vec)[0]; c[:2]+=4*r2*1j*L; c[:2]+=4*r2*pi*1j*(1 if s1==s2 else -1); return c
        # second shift: bulk uses A2(vertex)=A2(full)-(+-4); full minus  N i(p+k) A2(full)
        ok('phi dil-dil: A3-N i(p+k)A2 = -4r2 i L (p+k) + 4 pi i (e_p k+e_k p), sides %d %d'%(s1,s2),rich(f,80),[0,0,4j*pi,4j*pi],2e-2)
    # ---- phi sector, axion-dilaton
    kn2=kin2(2.); A=AxDil(kn2)
    ok('phi: axion phi amplitude = -2i p',fitv(-1j*2j*np.array([evalexp(d,[0.,1j,-1j]) for d in A.cphi]),kn2)[0],[-2j,0,0,0],1e-10)
    for s2 in (1,-1):
        for tau in (1,-1):
            ex=.5*(-s2*2*r2)*fitv(A_axkphi(A,tau),kn2)[0]
            def f(L):
                y0=L**-2.; x,w=xgrid(y0,14,y0*1e-5,1/L); a=-(A.VI(y0,x,-s2*1j*y0,s2)*w).sum(-1)
                x,w=xgrid(y0,14,1/L,1e6); b=-(A.VI(y0,x,tau*1j,s2)*w).sum(-1)
                c=fitv(a+b,kn2)[0]+ex; c[0]-=4*r2*L; return c
            ok('phi ax-dil: A3-N i(p+k)A2 = 4r2 L p - 4 pi e_k p, PCO sides dil %d ax %d'%(s2,tau),rich(f,80),[0,0,0,-4*pi],2e-2)
    print('   => f1(dilaton) = -2r2 i L + 2 pi i e(k), f1(axion)=0; trace -20r2 i L + 4r2 pi i')
    # ---- sign of A1 relative to the annulus entry: 1/2 A_{dil kk} P with integrand 2i tr(e)/(x^2(1+x^2))
    L=300.; x,w=xgrid(1/L,20,1/L,1e5); ann=(1j/r2)*.25*2j*2*r2*np.sum(w/(x**2*(1+x**2)))
    ok('annulus entry in these signs = pi - 2L (thesis: 2L - pi), so thesis units flip the sign of dtau',ann,pi-2*L,2e-2)
    # ---- theta sector
    X=-8*r2*1j; Nth=-4*r2*pi*1j
    ok('N_theta A1 / N_theta = N_phi A1 / N_phi = 2/pi',[X/Nth,(-2*r2)/(-r2*pi)],2/pi,1e-12)
    x,w=xgrid(1e-4,10,1e-4,1e4)
    res=[]
    for par in (dict(s=4.,a=.6,b=.4,c=.3,d=.8),dict(s=2.5,a=.3,b=-.7,c=.5,d=-1.1)):
        T,Q=setup(par.pop('s'),**par); s=T.s
        co=sum(c_[q]*Q.CO(q) for q in c_); ok('theta: <theta Lambda> = N_theta A1',fitM(T,co)[0],[X,0,0,0],1e-9)
        AK={q:(Q.COOk(q,x)*w).sum(-1) for q in c_}
        e1=(T.k@T.ep@T.k)/s*4/r2; e2=(T.p@T.ek@T.p)/s*4/r2
        def h(L,sd=1):
            y0=L**-2.; yy,ww=glog(y0,1,30,24); I=s*np.sum(ww*(1+yy*yy)*(1-yy)**(s-1)/(yy*(1+yy)**(s+1)))
            fa=fitM(T,sum(c_[q]*bulkint(Q,'x',q,y0,1,ny=12,nx=10) for q in c_))[0]
            fd=fitM(T,sum(c_[q]*(bulkint(Q,'d',q,y0,sd,ny=12,nx=10)+.5*CK(sd)*AK[q]) for q in c_))[0]
            fa[0]-=Nth*(8*I-e2)/r2; fd[0]-=Nth*(-1j)*(8*I-2*e1-e2)/r2
            return np.array([-fa/X/r2,-1j*fd/X/r2])
        H=rich2(h,20)
        ok('theta axion part:   h = pi/2 + pi/4 l_k p (slashed)',H[0],[pi/2,0,pi/4,0],6e-3)
        ok('theta dilaton part: h = pi/2 + pi/4 l_p p + pi/4 l_k p',H[1],[pi/2,pi/4,pi/4,0],6e-3)
    # ---- theta: picture-changer sides
    T,Q=setup(4.)
    for q in c_:
        sg=1 if q=='NSR' else -1
        for sd in (1,-1):
            kN=.5*CK(sd)*(Q.COOk(q,x)*w).sum(-1); kR=.5*CK(sd)*(COOkX(Q,q,x,-sg*1j)*w).sum(-1)
            def f(L):
                y0=L**-2.; x2,w2=xr(y0,1./L,1e6,12)
                tN=bulkint(Q,'d',q,y0,sd,ny=12,nx=10)+kN+(Q.VIL(q,y0,x2,sg*1j*y0,0.,sd)*w2).sum(-1)
                tR=bulkint(Q,'d',q,y0,sd,True,ny=12,nx=10)+kR+(Q.VIL(q,y0,x2,-sg*1j*y0,0.,sd)*w2).sum(-1)
                return (1j/r2)*hx(T,c_[q]*(tN-tR))
            y0=40**-2.; x1,w1=xr(y0,y0*1e-5,1/40.,12); wall=((1j/r2)*hx(T,c_[q]*(Q.VIL(q,y0,x1,sg*1j*y0,-sg*1j*y0,sd)*w1).sum(-1))[0]).real
            ok('theta %s, dilaton side %d: same total for Lambda PCO on NS or R side (inner-wall term alone %.2f)'%(q,sd,wall),rich(f,20),0,1e-2)
    y0=40**-2.; x2,w2=xr(y0,1/40.,1e6,12)
    for q in c_:
        sg=1 if q=='NSR' else -1
        xe=[(1j/r2)*hx(T,.5*CK(1)*c_[q]*(COOkX(Q,q,x,wc)*w).sum(-1))[0] for wc in (sg*1j,-sg*1j)]
        ok('theta %s: kappa^1 exchange is %+d*(pi/2, -3pi/2) for NS, R side'%(q,sg),xe,[sg*pi/2,-sg*3*pi/2],3e-3)
    d=sum(c_[q]*(Q.VId(q,y0,x2,1j,-1j)*w2).sum(-1) for q in c_)
    ok('theta: moving the dilaton PCO i -> -i on the theta-dilaton wall costs nothing',hx(T,d),0,1e-8)
    # ---- traces
    trl=np.trace(up(T.lp)@lo(T.p)); ok('tr(l_p p slashed)=16',trl,16,1e-9)
    print('\nIn thesis units (A1=-2/pi, annulus = -pi+2L):')
    print('  phi  : 10 dU + dU\'\'  ->  4 pi - 20 L       (dilaton 4 pi - 20 L, axion 0)   printed: -pi - 10 L')
    print('  theta: 16 dV          ->  20 pi            (axion 8 pi, dilaton 12 pi)      printed: 16 pi')
    print('FAILURES:',FAIL)
    raise SystemExit(bool(FAIL))
if __name__=='__main__': main()
