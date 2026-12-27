import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np, itertools
pi=np.pi
# theory: nodes list (type,n); coordinates orthogonal; coroot basis, K diag form given as Gram matrix in ambient coords
def e(d,i,s=1): v=np.zeros(d); v[i]=s; return v
def node(T,n):
    """dim of ambient, positive roots, coroot basis, gamma (kappa=gamma*Euclid), h, rk, |P/Q^v|, vector weights"""
    if T=="A": 
        d=n; pos=[e(d,i)-e(d,j) for i in range(d) for j in range(i+1,d)]; cb=[e(d,i)-e(d,i+1) for i in range(d-1)]
        return d,pos,cb,1,n,n-1,n,[e(d,i) for i in range(d)]
    if T=="G2":
        d=3; sh=[(1,-1,0),(-1,0,1),(0,-1,1)]; lo=[(-2,1,1),(1,-2,1),(-1,-1,2)]
        # long roots length^2 6 -> kappa must give them 2: on roots divide by 3 ; on coweights kappa=3*Euclid
        pos=[np.array(s,float) for s in sh+lo]; cb=[np.array((1,-1,0),float),np.array((-2,1,1),float)/3]
        W=[np.array(s,float) for s in sh]; return d,pos,cb,3,4,2,1,W+[-w for w in W]+[np.zeros(3)]
    d=n; pos=[e(d,i)+s*e(d,j) for i in range(d) for j in range(i+1,d) for s in(1,-1)]
    cb=[e(d,i)-e(d,i+1) for i in range(d-1)]
    vec=[s*e(d,i) for i in range(d) for s in(1,-1)]
    if T=="B": pos+=[e(d,i) for i in range(d)]; cb+=[2*e(d,d-1)]; return d,pos,cb,1,2*n-1,n,2*1,vec+[np.zeros(d)]
    if T=="C": pos+=[2*e(d,i) for i in range(d)]; cb+=[e(d,d-1)]; return d,pos,cb,2,n+1,n,2*1,vec
    if T=="D": cb+=[e(d,d-2)+e(d,d-1)]; return d,pos,cb,1,2*n-2,n,4,vec
class Th:
    def __init__(s,nodes,matter,Gz):
        """matter: list of (function(vecs)->weights in ambient, r, xi)"""
        N=[node(*x) for x in nodes]; s.N=N; D=sum(n[0] for n in N); off=np.cumsum([0]+[n[0] for n in N]); s.off=off; s.D=D
        def emb(a,v): w=np.zeros(D); w[off[a]:off[a+1]]=v; return w
        s.pos=np.array([emb(a,r) for a,n in enumerate(N) for r in n[1]]); s.cb=np.array([emb(a,r) for a,n in enumerate(N) for r in n[2]])
        s.K=np.concatenate([np.full(n[0],n[3]*n[4],float) for n in N]); s.rk=sum(n[5] for n in N); s.dim=2*len(s.pos)+s.rk
        s.vec=[np.array([emb(a,v) for v in n[7]]) for a,n in enumerate(N)]
        def adj(a):
            p=np.array([emb(a,r) for r in N[a][1]]); return np.vstack([p,-p,np.zeros((N[a][5],D))])
        s.adj=adj; s.mat=[(f(s),r,x) for f,r,x in matter]; s.Gz=Gz
        s.rho=s.pos.sum(0)/2
        # t_*: <v,t>_K=<rho,v> on span of coroots -> t=proj(rho)/K
        s.tst=s.rho/s.K
        # checks: anomalies
        for a,n in enumerate(N):
            idx=slice(off[a],off[a+1]); v=s.cb[[i for i,c in enumerate(s.cb) if np.any(c[idx])][0]]; kv=n[3]*v@v
            T=[((W@v)**2).sum()/kv for W,_,_ in s.mat]
            assert abs(sum(t*(r-1) for t,(_,r,_) in zip(T,s.mat))+2*n[4])<1e-9,("R anomaly",a)
            assert abs(sum(t*x for t,(_,r,x) in zip(T,s.mat)))<1e-9,("flavour",a)
        rng=np.random.default_rng(0); z=rng.normal(size=len(s.cb))@s.cb
        assert abs(sum(((W@z)**3).sum() for W,_,_ in s.mat))<1e-8
def anti(V): return np.array([V[i]+V[j] for i in range(len(V)) for j in range(i+1,len(V))])
def sym(V): return np.array([V[i]+V[j] for i in range(len(V)) for j in range(i,len(V))])
def bif(V,W): return np.array([v+w for v in V for w in W])
class Ev:
    def __init__(s,th,om,eta):
        s.th=th; s.om=om; s.eta=eta; s.w=om-eta/2; s.q=np.exp(2j*pi*om); s.M=int(40/(2*pi*om.imag))+3
        s.De=[r*s.w+x for _,r,x in th.mat]; k=np.arange(s.M); s.qk=s.q**k
        s.qt=np.exp(-2j*pi/om)
        s.cur=[d-np.floor(d.real-d.imag*om.real/om.imag) for d in s.De]; s.y=[np.exp(-2j*pi*c/om) for c in s.cur]
        s.k0eps=min(min(-np.log(abs(y)),-np.log(abs(s.qt/y))) for y in s.y)
    def lth(s,x):
        Z=np.exp(2j*pi*np.asarray(x))[...,None]; return (np.log1p(-Z*s.qk)+np.log1p(-s.q*s.qk/Z)).sum(-1)
    def dlth(s,x):
        Z=np.exp(2j*pi*np.asarray(x))[...,None]; a=Z*s.qk; b=s.q*s.qk/Z; return 2j*pi*(-a/(1-a)+b/(1-b)).sum(-1)
    def lG(s,x):
        Z=np.exp(2j*pi*np.asarray(x))[...,None]; k=np.arange(s.M)
        return ((k+1)*(np.log1p(-s.q**2*s.qk/Z)-np.log1p(-s.qk*Z))).sum(-1)
    def logQ(s,u):
        g=2j*pi*0+np.zeros(s.th.D,complex)
        for (W,_,_),d in zip(s.th.mat,s.De):
            x=W@u+d; g+=W.T@(-1j*pi*x*x/s.w+1j*pi*x-s.lth(x))
        L=s.th.cb@g+2j*pi*(s.th.cb@s.th.rho); return L-2j*pi*np.round(L.imag/2/pi)
    def Jm(s,u):
        J=np.zeros((s.th.D,)*2,complex)
        for (W,_,_),d in zip(s.th.mat,s.De):
            x=W@u+d; J+=W.T@((-2j*pi*x/s.w+1j*pi-s.dlth(x))[:,None]*W)
        return s.th.cb@J@s.th.cb.T
    def newton(s,u,n=40):
        for _ in range(n):
            f=s.logQ(u); d=np.linalg.solve(s.Jm(u),-f)
            u=u+d@s.th.cb
            if abs(d).max()<1e-15: break
        return u,abs(s.logQ(u)).max()
    def direct(s,u):
        t=s.th; H=np.linalg.slogdet(s.Jm(u)/(2j*pi)); lH=np.log(H[0])+H[1]
        lZ=sum(s.lG(W@u+d).sum() for (W,_,_),d in zip(t.mat,s.De))+(s.lth(t.pos@u)+s.lth(-t.pos@u)).sum()
        return 2*t.rk*np.log1p(-s.q*s.qk).sum()+lZ+np.log(t.Gz)-lH
    def P(s):
        t=s.th; hat=[d/s.w for d in s.De]; R3=sum(len(W)*(h-1)**3 for (W,_,_),h in zip(t.mat,hat))+t.dim; R1=sum(len(W)*(h-1) for (W,_,_),h in zip(t.mat,hat))+t.dim
        return -1j*pi/(3*s.om**2)*s.w*(s.w**2*R3-(.25+s.om**2/2)*R1)
    def terms(s,u):
        t=s.th; T=u/s.om; dl=u-s.om*t.tst; Lm=int(40/s.k0eps)+2; tail=0; lead=0
        adj=np.vstack([t.pos,-t.pos])
        for l in range(1,Lm+1):
            Q=s.qt**l; c=1j/(2*pi*l)-Q/(s.om*(1-Q))
            for (W,_,_),d,y in zip(t.mat,s.cur,s.y):
                chi=d-s.om-.5; A=c-(chi+.5)/s.om; Ap=c+(chi-.5)/s.om
                X=np.exp(-2j*pi*l*(W@T)).sum(); Y=np.exp(2j*pi*l*(W@T)).sum()
                tail+=(A*y**l*X-Ap*(s.qt/y)**l*Y)/(l*(1-Q))
            tail-=2*Q/(l*(1-Q))*(np.exp(2j*pi*l*(adj@T)).sum()+t.rk)
        quad=1j*pi*s.eta/s.om**2*(t.K*dl*dl).sum()
        sines=2*np.log(np.sin(pi*(t.pos@T))/np.sin(pi*(t.pos@t.tst))).sum()
        K=2j*pi*s.eta/s.om*(t.cb*t.K)@t.cb.T
        D=np.linalg.slogdet(np.linalg.solve(K,s.Jm(u))); ld=np.log(D[0])+D[1]
        return tail,quad,sines,-ld,np.abs(dl).max()
def red(z): return z-2j*pi*np.round(z.imag/2/pi)
adj=lambda a: (lambda s:s.adj(a))
def theory(name,n):
    """returns Th"""
    x1,x2=.021+.013j,-.017+.019j
    if name[:3]=="SYM": 
        T=name[3:]; Gz={"A":n,"B":2,"C":2,"D":4,"G2":1}[T]
        return Th([(T,n)],[(adj(0),.62,x1),(adj(0),.65,x2),(adj(0),.73,-x1-x2)],Gz)
    if name=="Laufer":
        xb=.05+.03j
        return Th([("A",n),("A",2*n)],[(adj(1),.5,0),(adj(1),.75,0),(lambda s:bif(-s.vec[0],s.vec[1]),.5,xb),(lambda s:bif(s.vec[0],-s.vec[1]),.5,-xb)],n)
    if name=="SpAF": # Sp(n) adj + 2 antisym + 8 fund
        def an(s):
            W=anti(s.vec[0]); i=np.where(~W.any(1))[0][0]; return np.delete(W,i,0)
        xa=.03+.01j; xf=.02-.01j
        # (n+1)xadj+(n-1)(x1+x2)+4 xf=0  (T=2*index)
        x2_=-xa+.011; xad=-((n-1)*(.011)+4*xf)/(n+1)
        return Th([("C",n)],[(adj(0),2/3,xad),(an,2/3,xa),(an,2/3,x2_)]+[(lambda s:s.vec[0],2/3,xf)]*8,1)
    if name=="SUSA": # SU(n) adj + S+Sbar+A+Abar
        xs=.02+.01j; xa=.013j
        return Th([("A",n)],[(adj(0),.62,.015),(lambda s:sym(s.vec[0]),.67,xs-.0),(lambda s:sym(-s.vec[0]),.67+0,-xs),(lambda s:anti(s.vec[0]),.0,0),(lambda s:anti(-s.vec[0]),0,0)],np.gcd(2,n)) if False else \
          Th([("A",n)],[(adj(0),2/3,.015),(lambda s:sym(s.vec[0]),2/3,xs-.015*n/(n+2)),(lambda s:sym(-s.vec[0]),2/3,-xs),(lambda s:anti(s.vec[0]),2/3,xa-.015*n/(n-2)),(lambda s:anti(-s.vec[0]),2/3,-xa)],int(np.gcd(2,n)))
    if name=="SOSp": # so(2n+2) x sp(n), adjoints + 2 bifund
        return Th([("D",n+1),("C",n)],[(adj(0),2/3,.02+.01j),(adj(1),2/3,.02+.01j),(lambda s:bif(s.vec[0],s.vec[1]),2/3,.03-.03j),(lambda s:bif(s.vec[0],s.vec[1]),2/3,-.05+.02j)],4)
    if name=="BSp": # so(2n+1) x sp(m): not conformal but anomaly-free R fixed: solve r
        raise
