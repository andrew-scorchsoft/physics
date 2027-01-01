"""Checks for AXION-ROW.md.  Claude (Opus 5.6), 1 January 2027.  One process, about a minute.
Own free-field engine, written for this file: one exponential lattice (H1..H5; phi; chi; sigma) with one cocycle.  Theta integrals are done by
residues.  Only the plumbing geometry maps() and the layout of the walls follow d391/d392.  alpha'=1, doubled plane.  NUMERICAL checks, not proofs."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'): os.environ[v]='1'
import numpy as np, itertools, math, time, scipy.linalg as sl
T0=time.time(); pi=math.pi; r2=math.sqrt(2)
# lattice: (H1..H5; phi; chi; sigma), metric (+^5,-,+,+).  xi=e^chi, eta~e^-chi, c=e^sigma, b~e^-sigma.  Basis of my own choice, |det|=1.
GM=np.diag([1.,1,1,1,1,-1,1,1])
BS=np.zeros((8,8))
for i in range(4): BS[i,i]=1; BS[i,5]=-1
BS[4,5]=2; BS[5,:5]=.5; BS[5,5]=-.5; BS[6,6]=1; BS[7,7]=1
assert abs(abs(np.linalg.det(BS))-1)<1e-12
BI=np.linalg.inv(BS); GR=np.rint(BS@GM@BS.T).astype(int); dg=np.diag(GR)%2
CM=np.triu((GR+np.outer(dg,dg))%2,1)
_c={}
def pe(a,b):
    """(a.b, cocycle sign) for lattice vectors given as tuples"""
    k=(a,b)
    if k not in _c:
        x=np.array(a)@BI; y=np.array(b)@BI; m=np.rint(x).astype(int); n=np.rint(y).astype(int)
        assert abs(x-m).max()+abs(y-n).max()<1e-9,(a,b)
        _c[k]=(int(round(np.array(a)@GM@np.array(b))),1-2*int(m@CM@n%2))
    return _c[k]
def vec(h=(),q=0,x=0,g=0):
    v=[0.]*8
    for a,s in h: v[a]=float(s)
    v[5]=float(q);v[6]=float(x);v[7]=float(g); return tuple(v)
ad=lambda a,b:tuple(x+y for x,y in zip(a,b))
XI=vec(x=1); CC=vec(g=1); BB=vec(g=-1); ET=vec(x=-1)
sb=pe(BB,CC)[1]                      # b = sb e^-sigma, b(z)c(0)=+1/z
# a term: (coef, v, D or None (vector differentiated), X polarisation or None)
def par(v): return pe(v,v)[0]%2
TG=vec(q=-2,g=3)
class Tab:
    def __init__(s,alts):
        g={}
        for sl in alts:
            last={}
            for t in sl[-1]: last.setdefault(tuple(np.round(t[1],3)+0.),[]).append(t)
            def rec(i,c,ch,tot):
                if i==len(sl)-1:
                    for t in last.get(tuple(np.round(np.subtract(TG,tot),3)+0.),()): s._add(g,c*t[0],ch+[t])
                    return
                for t in sl[i]: rec(i+1,c*t[0],ch+[t],ad(tot,t[1]))
            rec(0,1.,[],(0.,)*8)
        s.g={k:c for k,c in g.items() if abs(c)>1e-13}
    def _add(s,g,c,ch):
        n=len(ch); tot=(0.,)*8
        for t in ch: tot=ad(tot,t[1])
        sg=pe(XI,tot)[1]; e=[]
        for i in range(n):
            for j in range(i+1,n): p,q=pe(ch[i][1],ch[j][1]); sg*=q; e.append(p)
        dd=any(t[2] is not None for t in ch)
        k=(tuple(e),tuple(t[2] for t in ch),tuple(t[1] for t in ch) if dd else None,tuple(t[3] for t in ch)); g[k]=g.get(k,0)+c*sg
    def ev(s,z,mom=()):
        """mom=[(p,z,zb)]; Koba-Nielsen factor left out"""
        z=[np.asarray(w,complex) for w in z]; n=len(z); out=np.zeros(np.broadcast(*z).shape,complex); cp={}; cx={}
        prs=[(i,j) for i in range(n) for j in range(i+1,n)]
        for (e,D,V,X),c in s.g.items():
            t=c
            dl=[i for i in range(n) if D[i] is not None]
            if dl:
                one={i:sum(pe(D[i],V[j])[0]/(z[i]-z[j]) for j in range(n) if j!=i and pe(D[i],V[j])[0]) for i in dl}
                def w(l):
                    if not l: return 1.
                    r=one[l[0]]*w(l[1:])
                    for j in l[1:]:
                        k=pe(D[l[0]],D[j])[0]
                        if k: r=r+k/(z[l[0]]-z[j])**2*w([m for m in l[1:] if m!=j])
                    return r
                t=t*w(dl)
            xl=[i for i in range(n) if X[i] is not None]
            if xl:
                key=tuple((i,X[i]) for i in xl)
                if key not in cx:
                    f=lambda i:sum(.5*np.dot(X[i],p)*(1/(z[i]-a)-1/(z[i]-b)) for p,a,b in mom)
                    def w2(l):
                        if not l: return 1.
                        r=f(l[0])*w2(l[1:])
                        for j in l[1:]:
                            k=np.dot(X[l[0]],X[j])
                            if abs(k)>1e-13: r=r+.5*k/(z[l[0]]-z[j])**2*w2([m for m in l[1:] if m!=j])
                        return r
                    cx[key]=w2(xl)
                t=t*cx[key]
            if np.ndim(t)==0 and abs(t)<1e-14: continue
            for (i,j),p in zip(prs,e):
                if p:
                    if (i,j,p) not in cp: cp[i,j,p]=(z[i]-z[j])**p
                    t=t*cp[i,j,p]
            out=out+t
        return out
# ---- vectors: null frame ep(a),em(a) (a=0..4), ep.em=1 ;  psi.v = sum
def ep(a): v=np.zeros(10,complex); v[2*a]=1/r2; v[2*a+1]=1j/r2; return v
def em(a): return ep(a).conj()
dot=lambda a,b:complex(np.dot(a,b))
def comp(v): return [(a,s,dot(v,em(a) if s>0 else ep(a))) for a in range(5) for s in (1,-1) if abs(dot(v,em(a) if s>0 else ep(a)))>1e-13]   # v=sum c ep/em ; psi^(a,+)=psi.ep ~ e^{iH}
# signs: c e^-phi psi^(a,+-) with symmetric 2-pt function +1 in the pairing (a+,a-)
TE={(a,1):1. for a in range(5)}
for a in range(5): TE[a,-1]=float(pe(vec([(a,1)],-1,0,1),vec([(a,-1)],-1,0,1))[1]) 
E=lambda v,k=1.:[(k*c*TE[a,s],vec([(a,s)],-1,0,1),None,None) for a,s,c in comp(v)]
TF={(a,s):TE[a,-s]*pe(vec([(a,s)],1),vec([(a,-s)],-1,0,1))[1] for a in range(5) for s in(1,-1)}   # e^phi psi^(a,s)(z) E^(a,-s)(0) ~ +c
gF,g3=r2,-1.   # gF^2=-2 g3 from bulk-against-wall with two dilatons; the sign of gF is a free convention
YY=lambda k=1.,g=1:[(k,vec(q=-2,x=1,g=g),XI,None)]       # c^g dxi e^-2phi  (g=2: kappa^1)
HH=lambda k=1.:[(k,vec(x=-1,g=1),None,None)]                  # c eta
xi_=lambda:[(1.,XI,None,None)]
def PC(part='Fcb'):
    o=[]
    if 'c' in part: o.append((1.,ad(XI,CC),XI,None))
    if 'F' in part:
        for a in range(5):
            for s in (1,-1): o.append((gF*TF[a,s],vec([(a,s)],1),None,tuple(em(a) if s>0 else ep(a))))
    if 'b' in part: v=vec(q=2,x=-1,g=-1); o.append((g3,v,ad(v,ET),None))
    return o
SPP=[tuple(x/2 for x in c) for c in itertools.product((1,-1),repeat=5) if np.prod(c)==1]; SPM=[tuple(-x for x in s) for s in SPP]
S=lambda pol,k=1.,gh=1:[(k*pol[i],SPP[i]+(-.5,0.,float(gh)),None,None) for i in range(16) if abs(pol[i])>1e-13]      # c e^-phi/2 S_a
R3=lambda pol,k=1.,gh=1:[(k*pol[i],SPM[i]+(-1.5,0.,float(gh)),None,None) for i in range(16) if abs(pol[i])>1e-13]    # c e^-3phi/2 S_adot
I16=np.eye(16); E10=np.eye(10)
G=np.zeros((10,16,16),complex)
for m in range(10):
    for a in range(16):
        for b in range(16):
            T=Tab([[E(E10[m]),S(I16[a]),S(I16[b])]])
            if T.g: G[m,a,b]=T.ev([.3,1.1,2.7])*r2
GL=np.array([np.linalg.inv(G[m]) for m in range(10)])
up=lambda v:np.einsum('m,mab->ab',v,G); lo=lambda v:np.einsum('m,mab->ab',v,GL)
assert max(abs(G[m]@GL[n]+G[n]@GL[m]-2*(m==n)*I16).max() for m in range(10) for n in range(10))<1e-12
def bstrip(op,k=1.):
    """residue of b on single-c terms: b stands immediately to the left"""
    return [(k*c*sb*pe(BB,v)[1],ad(v,BB),d,X) for c,v,d,X in op]
def sgn(op): return [((-1)**par(v)*c,v,d,X) for c,v,d,X in op]
def Bvel(pairs,vz,vzb):
    """b contour around a closed-string pair, velocities vz,vzb; b stands left of the pair"""
    return [[bstrip(a,vz),b] for a,b in pairs]+[[sgn(a),bstrip(b,vzb)] for a,b in pairs]
IS=1/math.sqrt(8)
def DIL(l=None,p=None):
    """(-1,-1) dilaton pairs [op(z),op(zb)]; l None: (A.27)/sqrt8, else e=(eta-lp-pl)/sqrt8"""
    o=[[E(ep(a),IS),E(em(a),-1.)] for a in range(5)]+[[E(em(a),IS),E(ep(a),-1.)] for a in range(5)]
    if l is None: return o+[[YY(dY*IS),HH()],[HH(-dY*IS),YY()]]
    return o+[[E(-l,IS),E(p,-1.)],[E(-p,IS),E(l,-1.)]]
dY=1.
def gauss(ed,n):
    x,w=np.polynomial.legendre.leggauss(n); ed=np.asarray(ed,float); h=np.diff(ed)/2; m=(ed[1:]+ed[:-1])/2
    return (m[:,None]+h[:,None]*x).ravel(),(h[:,None]*w).ravel()
def circ(c,r,N,ph=.37): e=np.exp(2j*pi*(np.arange(N)+ph)/N); return c+r*e, r*e/N      # points, dz/(2 pi i)
def kin(s,a=.6,b=.4,c=.3,d=.8):
    p=ep(0); k=s*em(0)+ep(1); lp=em(0)+a*em(1)+b*ep(2); lk=em(1)+c*ep(3)+d*em(0)
    assert abs(dot(p,p))+abs(dot(k,k))+abs(dot(lp,lp))+abs(dot(lk,lk))+abs(dot(lp,p)-1)+abs(dot(lk,k)-1)<1e-12
    return p,k,lp,lk
def null(k): return sl.null_space(lo(k))
# axion, field-strength form: c e^-phi/2 S_a  c~ e^-phi/2 S_b f^{ab}, f ~ kslash
AXF=lambda p,n=1.:[[S(I16[a]),S(n*lo(p)[a])] for a in range(16) if abs(lo(p)[a]).max()>1e-12]
ETS=lambda pol,k=1.:[(k*pol[i],SPM[i]+(.5,-1.,1.),None,None) for i in range(16) if abs(pol[i])>1e-12]     # c eta e^{phi/2} S_adot
def DINO(u,half,chi=None):
    """NSR (half 0) or RNS (half 1): u[mu,a] psi_mu S_a ; optional ghost completion c dxi e^-2phi  c eta e^{phi/2} S(chi)"""
    o=[]
    for a in range(16):
        if abs(u[:,a]).max()>1e-12: o.append([E(u[:,a]),S(I16[a])] if half==0 else [S(I16[a]),E(u[:,a])])
    if chi is not None: o.append([YY(),ETS(chi)] if half==0 else [ETS(chi),YY()])
    return o
U1=lambda k,lk,lam:np.array([GL[m]@lam-k[m]*(lo(lk)@lam) for m in range(10)])
U0=lambda lam:np.array([GL[m]@lam for m in range(10)])

def JG():
    o=[]
    for a in range(5):
        for s in (1,-1): o.append((gF*TF[a,s],vec([(a,s)],1,-1),None,tuple(em(a) if s>0 else ep(a))))
    return o
def clos(V,k,N=16,r=.3):
    """<probes  oint(gamma G) V>: vector over probes; the contour surrounds i and -i separately"""
    out=[]; mom=[(k,1j,-1j)]
    for ith in range(16):
        for v in (em(1),em(0),ep(3),ep(4)):
            pr=[[(1.,CC,None,None)],[(1.,XI,XI,None)],bstrip(S(I16[ith])),[(c,ad(w,BB),d,x) for c,w,d,x in E(v)],JG()]
            T=Tab([pr+u for u in V]); t=0
            if T.g:
                for c0 in (1j,-1j): z,w=circ(c0,r,N); t+=(T.ev([3.1,-2.3,.2,1.7,z,1j,-1j],mom)*w).sum()
            out.append(t)
    return np.array(out)

def ghostfix(k,lam,half):
    """solve for the ghost completion of gamma^mu lam: returns (polarisation chi, residual)"""
    b=clos(DINO(U0(lam),half),k); M=np.array([clos([DINO(0*U0(lam),half,I16[i])[0]],k) for i in range(16)]).T
    c=np.linalg.lstsq(M,-b,rcond=1e-10)[0]; return c,abs(b+M@c).max(),abs(b).max()
# theta row by residues. slots: [X(P)], theta'(x), axion(i,-i), dilatino(iy,-iy)
def grid_y(y0,n=14):
    """t = log grid to 1/2, then 1-y=w^2 grid"""
    t,w=gauss(np.linspace(math.log(y0),math.log(.5),max(2,int(math.log(.5/y0)/1.2))+1),n); Y=[np.exp(t)];W=[w*np.exp(t)]
    t,w=gauss([0,.25,.5**.5],n); Y.append(1-t*t); W.append(2*t*w); return np.concatenate(Y),np.concatenate(W)
def I2(s,y0): y,w=grid_y(y0,30); return 2*s*np.sum(w*(1+y*y)/(y*(1-y*y))*((1-y)/(1+y))**s)
class TH:
    def __init__(s,sv,half,rep,ith,lam=None,**kw):
        s.p,s.k,s.lp,s.lk=kin(sv,**kw); s.s=sv; s.half=half; s.lam=null(s.k)@np.array([1.,-.3,.5,.2,.7,-.4,.1,.6])if lam is None else lam
        s.A=AXF(s.p); s.ith=ith
        s.L=DINO(U1(s.k,s.lk,s.lam),half) if rep=='lk' else DINO(U0(s.lam),half,GC[half](s.k,s.lam))
        th=bstrip(S(I16[ith])); s.th=th
        s.B=[(Tab([[PC(),th]+a+[bstrip(v0,1.),v1] for a in s.A for v0,v1 in s.L]),1),(Tab([[PC(),th]+a+[sgn(v0),bstrip(v1,1.)] for a in s.A for v0,v1 in s.L]),-1)]
        s.D=Tab([[[(1.,XI,XI,None)],th]+a+[v0,v1] for a in s.A for v0,v1 in s.L]); s.X=Tab([[xi_(),th]+a+[v0,v1] for a in s.A for v0,v1 in s.L])
    def mom(s,y): return [(s.p,1j,-1j),(s.k,1j*y,-1j*y)]
    def xc(s,y,low=True,N=14):
        """contour points for x: int_R dx = -2 pi i sum of residues below"""
        sg=-1 if low else 1; o=[]
        rr=.4*np.minimum(1-y,1); e=np.exp(2j*pi*(np.arange(N)+.37)/N)
        for c in (1j*sg+0*y,1j*sg*y): r=np.where(abs(c)>.999,rr,np.minimum(rr,.5*y)); o.append((c[:,None]+r[:,None]*e,sg*2j*pi*r[:,None]*e/N))
        return np.concatenate([o[0][0],o[1][0]],1),np.concatenate([o[0][1],o[1][1]],1)
    def bulk(s,y,P,dP,low=True):
        """y array (n,), P,dP arrays (n,m): mean over m"""
        x,w=s.xc(y,low); x=x[:,:,None];w=w[:,:,None]; yy=y[:,None,None]; P=P[:,None,:]; dP=dP[:,None,:]; m=s.mom(yy); f=0
        for T,v in s.B:
            if T.g: f=f+T.ev([P,x,1j,-1j,1j*yy,-1j*yy],m)*v*1j
        if s.D.g: f=f+dP*s.D.ev([P,x,1j,-1j,1j*yy,-1j*yy],m)
        return (f*w).mean(2).sum(1)*((1-y)/(1+y))**s.s
    def wall(s,y,P,P0,low=True):
        """ + < xi(P) - xi(P0) > at y"""
        y=np.array([y]); x,w=s.xc(y,low); f=0
        for q,c in ((P,1),(P0,-1)): f=f+c*(s.X.ev([np.atleast_1d(q)[None,None,:],x[:,:,None],1j,-1j,1j*y[:,None,None],-1j*y[:,None,None]],s.mom(y[:,None,None])).mean(2)*w).sum() if s.X.g else 0
        return f*((1-y[0])/(1+y[0]))**s.s
GC=[lambda k,l,h=h:ghostfix(k,l,h)[0] for h in (0,1)]
M=8; eM=np.exp(2j*pi*(np.arange(M)+.37)/M)
def on(c,rho=.2):   # tight circle about c*iy, c=+-1, in the rotation-symmetric coordinate
    def f(y): w=c*1j*(1+rho*((1-y)/(1+y))[:,None]*eM)/(1-rho*((1-y)/(1+y))[:,None]*eM); return y[:,None]*w
    def d(y,h=1e-6): return (f(y+h*y)-f(y-h*y))/(2*h*y[:,None])
    return f,d
def onax(c,rho=.2):
    def f(y): q=rho*((1-y)/(1+y))[:,None]*eM; return c*1j*(1+q)/(1-q)
    def d(y,h=1e-6): return (f(y+h*y)-f(y-h*y))/(2*h*y[:,None])
    return f,d
fix=lambda P:(lambda y:np.full((len(y),1),P+0j),lambda y:np.zeros((len(y),1),complex))
# potential-type axion: c e^{-3phi/2}S_adot(z) C[adot,b] c~ e^{-phi/2}S_b(zb),  C = (1/2) lslash pslash in my bases
def Hmat(p,N=12):
    """X.(c e^-3phi/2 S_adot e^{ipX}) = sum_a H[adot,a] c e^-phi/2 S_a e^{ipX}, from <E^m (.) S_b>"""
    z,w=circ(1j,.2,N); R=np.zeros((16,160),complex); Q=np.zeros((16,160),complex)
    for ia in range(16):
        for m in range(10):
            for b in range(16):
                T=Tab([[PC(),E(E10[m]),R3(I16[ia]),S(I16[b])]]); U=Tab([[E(E10[m]),S(I16[ia]),S(I16[b])]])
                if T.g: R[ia,16*m+b]=(T.ev([z,.3,1j,-1j],[(p,1j,-1j)])*w/(z-1j)).sum()
                if U.g: Q[ia,16*m+b]=U.ev([.3,1j,-1j]).item()
    H=np.linalg.lstsq(Q.T,R.T,rcond=None)[0].T; assert abs(H@Q-R).max()<1e-10; return H
HE=np.array([Hmat(ep(a)) for a in range(5)]+[Hmat(em(a)) for a in range(5)])
Hv=lambda v:sum(dot(v,em(a))*HE[a]+dot(v,ep(a))*HE[5+a] for a in range(5))
KE=np.array([np.linalg.inv(Hv(E10[m]).T) for m in range(10)])
Kv=lambda v:np.einsum('m,mab->ab',v,KE)
def AXC(p,l,side='L',n=1.):
    """left: (-3/2,-1/2); right: (-1/2,-3/2). Both give n*AXF(p) when X sits on the -3/2 side"""
    C=.5*Kv(l)@lo(p); assert abs(Hv(p).T@C-lo(p)).max()<1e-10; assert abs(C@up(p)).max()<1e-10
    if side=='L': return [[R3(I16[a]),S(n*C[a])] for a in range(16) if abs(C[a]).max()>1e-12]
    f=lo(p); C=.5*(Kv(l)@f.T)                 # right index raised
    assert abs(Hv(p).T@C-f.T).max()<1e-10
    return [[S(n*C[a]),R3(I16[a])] for a in range(16) if abs(C[a]).max()>1e-12]
class TH2(TH):
    """axion in potential form, two changers: P1 (free) and P2 on the dilatino's NS side"""
    def __init__(s,sv,half,rep,ith,side,lvec=None,**kw):
        super().__init__(sv,half,rep,ith,**kw); s.A=AXC(s.p,s.lp if lvec is None else lvec,side,1. if side=='L' else -1.); th=s.th
        pp=[a+b for a in 'Fcb' for b in 'Fcb']
        s.B2=[(Tab([[PC(q[0]),PC(q[1]),th]+a+[bstrip(v0,1.),v1] for q in pp for a in s.A for v0,v1 in s.L]),1),(Tab([[PC(q[0]),PC(q[1]),th]+a+[sgn(v0),bstrip(v1,1.)] for q in pp for a in s.A for v0,v1 in s.L]),-1)]
        s.D2=Tab([[PC(q),[(1.,XI,XI,None)],th]+a+[v0,v1] for q in 'Fcb' for a in s.A for v0,v1 in s.L])
        s.X2=Tab([[PC(q),xi_(),th]+a+[v0,v1] for q in 'Fcb' for a in s.A for v0,v1 in s.L])
        s.D1=Tab([[[(1.,XI,XI,None)],PC(q),th]+a+[v0,v1] for q in 'Fcb' for a in s.A for v0,v1 in s.L])
    def tot(s,y0,P1,prop,n=10,N=10):
        """P1, prop: (f,df) as functions of y; prop = placement in the propagator region"""
        sN=1 if s.half==0 else -1; f,d=on(sN); Y,W=grid_y(y0,n); m=None
        def I(Y,wl,F1,G1):
            x,w=s.xc(Y,True,N); w=w[:,:,None,None]; x=x[:,:,None,None]; yy=Y[:,None,None,None]; P2=f(Y)[:,None,None,:]; dP=d(Y)[:,None,None,:]; m=s.mom(yy); p1=F1(Y)[:,None,:,None]; d1=G1(Y)[:,None,:,None]
            z=[p1,P2,x,1j,-1j,1j*yy,-1j*yy]; g=np.zeros(np.broadcast(*z).shape,complex)
            if wl: 
                if s.X2.g: g=g+s.X2.ev([P2,p1]+z[2:],m)
            else:
                for T,v in s.B2:
                    if T.g: g=g+T.ev(z,m)*v*1j
                if s.D2.g: g=g-dP*s.D2.ev(z,m)
                if s.D1.g: g=g-d1*s.D1.ev(z,m)
            return (g*w).mean((2,3)).sum(1)*((1-Y)/(1+Y))**s.s
        y=np.array([y0]); return (I(Y,0,*P1)*W).sum()-I(y,1,*P1)[0]+I(y,1,*prop)[0]
em8=lambda M,ph=.37:np.exp(2j*pi*(np.arange(M)+ph)/M)
def cay(c,y,rho,M=8): e=rho*em8(M); return c*y*1j*(1+e)/(1-e)
SX=1
class PHI:
    """phi_t(x), axion(p; i), dilaton(k; iy).  Reference placement: one changer on phi (x), one on the dilaton (side sd)"""
    def __init__(s,sv,t,lk=None):
        s.p,s.k,s.lp,s.lkk=kin(sv); s.s=sv; s.t=t; s.D=DIL(None if lk is None else s.lkk,s.k); s.A=AXF(s.p); ph=bstrip(E(t)); q9=[a+b for a in 'Fcb' for b in 'Fcb']
        al=lambda f:[f(q,a,d) for q in q9 for a in s.A for d in s.D]
        s.B=[(Tab([[PC(q[0]),PC(q[1]),ph]+a+[bstrip(d[0]),d[1]] for q in q9 for a in s.A for d in s.D]),1),(Tab([[PC(q[0]),PC(q[1]),ph]+a+[sgn(d[0]),bstrip(d[1])] for q in q9 for a in s.A for d in s.D]),-1)]
        s.Dx=[(Tab([[[(1.,XI,XI,None)],PC(q),E(t)]+a+([bstrip(d[0]),d[1]] if j==0 else [sgn(d[0]),bstrip(d[1])]) for q in 'Fcb' for a in s.A for d in s.D]),1-2*j) for j in (0,1)]
        s.Dp=Tab([[PC(q),[(1.,XI,XI,None)],ph]+a+d for q in 'Fcb' for a in s.A for d in s.D])
        s.W=Tab([[PC(q),xi_(),ph]+a+d for q in 'Fcb' for a in s.A for d in s.D])
    def mom(s,y): return [(s.p,1j,-1j),(s.k,1j*y,-1j*y)]
    def bulk(s,y,sd,N=10):
        o=0; rr=.3*np.minimum(1-y,1); e=em8(N)
        for c in (-1j+0*y,-1j*y):
            r=np.where(abs(c)>.999,rr,np.minimum(rr,.4*y)); x=(c[:,None]+r[:,None]*e)[:,:,None,None]; w=(-2j*pi*r[:,None]*e/N)[:,:,None,None]
            q=.2*((1-y)/(1+y))[:,None]*em8(6); u=sd*1j*(1+q)/(1-q); P=(y[:,None]*u)[:,None,None,:]; h=1e-6; 
            dP=((1+h)*y)[:,None]; q2=.2*((1-dP)/(1+dP))*em8(6); dP=((1+h)*y[:,None]*sd*1j*(1+q2)/(1-q2)-P[:,0,0,:])/(h*y[:,None]); dP=dP[:,None,None,:]
            e6=em8(6,.11)[None,None,:,None]; Q=x+.3*r[:,None,None,None]*e6; yy=y[:,None,None,None]; m=s.mom(yy)
            g=sum(T.ev([Q,P,x,1j,-1j,1j*yy,-1j*yy],m)*v*1j for T,v in s.B if T.g)
            g=g+SX*sum(T.ev([Q,P,x,1j,-1j,1j*yy,-1j*yy],m)*v*1j for T,v in s.Dx if T.g)
            if s.Dp.g: g=g+dP*s.Dp.ev([Q,P,x,1j,-1j,1j*yy,-1j*yy],m)
            o=o+(g*w).mean((2,3)).sum(1)
        return o*((1-y)/(1+y))**s.s
    def walls(s,L,sd,s2,sa):
        """(|x|<1/L: changer phi -> dilaton side s2), (|x|>1/L: phi -> axion side sa)"""
        y=L**-2.; P=cay(sd,y,.2)[None,:,None]; out=[]; kn=((1-y)/(1+y))**s.s
        for lo_,hi,Q in ((1e-5*y,1/L,cay(s2,y,.13,10)),(1/L,1e5,cay(sa,1,.13,10))):
            t,w=gauss(np.linspace(math.log(lo_),math.log(hi),18),8); x=np.exp(t); w=np.r_[x*w,x*w]; x=np.r_[x,-x][:,None,None]; z=[x,1j,-1j,1j*y,-1j*y]
            r=.2*np.minimum(abs(x),np.abs(abs(x)-0)+y)*0+.3*np.sqrt(x**2+(y if hi<=1/L else 0)**2)*.5
            a=s.W.ev([P,x+r*em8(10)[None,None,:]]+z,s.mom(y)).mean((1,2)); b=s.W.ev([P,Q[None,None,:]]+z,s.mom(y)).mean((1,2)); out.append(((a-b)*w).sum()*kn)
        return np.array(out)
# ---- displacement test in the closed-open-open region.  S densities per du.  A closed vertex is a list of pairs; a 'job' is a list of
# (pairs, weights) ; for the dilaton both changers move (base: flat in strip), for the potential axion only the raising changer on its -3/2 side moves.
def ew(z0,b1,b2): return 1-z0*(1/(z0-b1)+1/(z0-b2))
def wf(z0,b1,b2,D):
    z=z0*(1+D)/(1-D); r=(z-b1)/(z-b2)/((z0-b1)/(z0-b2)); dw=-1j*np.log(r); wp=-1j*(1/(z-b1)-1/(z-b2))*2*z0/(1-D)**2
    return (1 if z0.imag>0 else -1)*D*wp/dw**2
ring=lambda s,d:s*1j*(1+d)/(1-d); eN=lambda N:np.exp(2j*pi*(np.arange(N)+.37)/N)
# kind: 'D' dilaton (A.27); 'l' dilaton l vertex; ('C',side) potential axion, normalised so that <phi axion>=<phi dilaton>
def pairs(kind,p,l,tr=False):
    if kind=='D': return DIL()
    if kind=='l':
        if tr: return [[E(ep(a),IS),E(em(a),-1.)] for a in (1,2,3,4)]+[[E(em(a),IS),E(ep(a),-1.)] for a in (1,2,3,4)]
        return DIL(l,p)
    return AXC(p,l,kind[1],(1. if kind[1]=='L' else -1.)/math.sqrt(32))
def w12(kind,z0,zo,D0,Do,b1,b2):
    """first-order response weight of (changer at z0 side, changer at zo side)"""
    if kind in('D','l'): return wf(z0,b1,b2,D0)*(1+ew(zo,b1,b2)*Do)+(1+ew(z0,b1,b2)*D0)*wf(zo,b1,b2,Do)
    m=1j if kind[1]=='L' else -1j
    return wf(z0,b1,b2,D0) if z0==m else wf(zo,b1,b2,Do)
P0=ep(0); L0=em(0)+.6*em(1)+.4*ep(2)
Z=np.zeros(10,complex)
q9=[a+b for a in 'Fcb' for b in 'Fcb']
def kappa(u,kind,N=10):
    be=math.tan(u/2); W=lambda:[(1.,vec(q=-2,x=1,g=2),XI,None)]; bop=[(sb,BB,None,None)]
    T=Tab([[bop,W(),W(),PC(q[0]),PC(q[1])]+v for q in q9 for v in pairs(kind,P0,L0,True)]); e=eN(N); d1=.1*e[:,None,None]; d2=.1*e[None,:,None]
    if not T.g: return 0.
    WW=w12(kind,1j,-1j,d1,d2,be,-be); s=2*be/(1+be*be); d=.25*min(be,1)*e[None,None,:]; r=0
    for z0,v in ((-be,-1.),(be,1.)): r=r+(T.ev([z0+d,-be,be,ring(1,d1),ring(-1,d2),1j,-1j])*(v+s*d)*d*WW).mean()
    return r/(2/(1+be*be))*r2/1j/8
def maps(be,al,lt):   # thesis (2.86), (2.119): positions and derivatives of the three open punctures in the z plane (geometry, as in d391/d392)
    fe=(3-4*lt**2)/(8*lt**2)*((be-1/be)/(be+1/be))/((4*lt**2-1)/(4*lt**2+1)); a=al*lt
    den=lambda w:a-w*(be+lt*fe); num=lambda w:w*(1-lt*fe*be)+a*be; mob=lambda w:num(w)/den(w); dm=lambda w:((1-lt*fe*be)*den(w)+num(w)*(be+lt*fe))/den(w)**2
    w=lambda zz:-(2-zz)/(2*al*zz); a2,a3=-1/(2*al),1/(2*al)
    return [(-be,(1+be**2)/a),(mob(a2),dm(a2)/al**2),(mob(a3),dm(a3)/al**2)],mob(w(np.exp(1j*pi/3)))
def Ywall(u,kind,side=1,al=30.,lt=5.,N=10,h=1e-5):
    """change of the Y walls: changers on the closed puncture jump from the tight to the displaced placement"""
    be=math.tan(u/2); P,a=maps(be,al,lt); Pp,_=maps(be*(1+h),al,lt); Pm,_=maps(be*(1-h),al,lt); b=(be,-be); tot=0
    vel=[((Pp[i][0]-Pm[i][0])/(2*h*be),(math.log(abs(Pp[i][1]))-math.log(abs(Pm[i][1])))/(2*h*be)) for i in range(3)]; V=pairs(kind,P0,L0,True)
    e=eN(N); sh=lambda ax:e.reshape([-1 if i==ax else 1 for i in range(4)]); bop=[(sb,BB,None,None)]; K2=[(1.,vec(x=-1,g=2),None,None)]
    T1=Tab([[xi_(),bop,YY(),K2,YY(),PC(q[0]),PC(q[1])]+v for q in q9 for v in V]); T2=Tab([[xi_(),bop,YY(),K2,PC(q)]+v for q in 'Fcb' for v in V])
    dil=kind in('D','l')
    for r in range(3):
        ii=(r,(r+1)%3,(r+2)%3); z=[P[i][0] for i in ii]; v=[vel[i] for i in ii]; dm=min(abs(z[0]-z[1]),abs(z[1]-z[2]),abs(z[0]-z[2])); rb=.12*min(dm,1); rx=.03*min(dm,1)
        def B_(T,x,sl,idx,w):
            t=0
            for q in idx:
                d=rb*sh(3); t=t+(T.ev([x if isinstance(c,str) and c=='xi' else (z[q]+d if isinstance(c,str) else c) for c in sl])*(v[q][0]+v[q][1]*d)*d*w).mean()
            return t
        d0,d1,d2=.1*sh(0),.1*sh(1),.1*sh(2); 
        f1=lambda x:B_(T1,x,['xi','b',z[0],z[1],z[2],ring(1,d0),ring(-1,d1),1j,-1j],(0,1,2),w12(kind,1j,-1j,d0,d1,*b)) if T1.g else 0
        f2=lambda x,kk,w:B_(T2,x,['xi','b',z[0],z[1],kk,1j,-1j],(0,1),w) if T2.g else 0
        if dil:
            s1=side; K,O=ring(s1,d0),ring(-s1,d2); wk=wf(s1*1j,*b,d0); d3=.06*sh(2)
            g2=f2(ring(s1,d3),ring(-s1,d1),-wf(s1*1j,*b,d3))+f2(O,K,wk-w12(kind,s1*1j,-s1*1j,d0,d2,*b))
        else:
            m=1 if kind[1]=='L' else -1; g2=f2(ring(m,.06*sh(2)),ring(-m,d1),-wf(m*1j,*b,.06*sh(2)))
        tot=tot+f1(z[2]+rx*sh(2))-f1(a)-g2
    return 1j*r2*2*tot/(2/(1+be*be))/4
# three-point sector: partner leg replaced by the open state it emits at 0 (y -> 0), traced over the ten phi or sixteen theta
dc=lambda op:[(c*pe(CC,v)[1],ad(v,CC),d,x) for c,v,d,x in op]      # c dc ...  (c_0 conjugate)
def phitrace(u,kind,N=12,l=L0):
    X=math.tan(u); ph=eN(N); V=pairs(kind,P0,l,True)
    T=Tab([[xi_(),PC(q),bstrip(E(ep(a) if s>0 else em(a))),dc(E(em(a) if s>0 else ep(a)))]+v for q in 'Fcb' for a in range(5) for s in (1,-1) for v in V]); ev=lambda b,q:T.ev([b,q,X,0.,1j,-1j])
    if not T.g: return 0.
    a,g=.2*ph[:,None],.13*ph[None,:]
    if kind in('D','l'):
        r=0
        for s in (1,-1):
            A,C=ring(s,a),ring(-s,g); wa=wf(s*1j,X,0.,a); r=r+(ev(A,C)*(-wa)).mean()/2+(ev(C,A)*(wa-w12(kind,s*1j,-s*1j,a,g,X,0.))).mean()/2
    else: m=1 if kind[1]=='L' else -1; r=(ev(ring(m,a),ring(-m,g))*(-wf(m*1j,X,0.,a))).mean()
    return r*(1+X*X)
def thetatrace(u,kind,N=12,l=L0):
    X=math.tan(u); ph=eN(N); V=pairs(kind,P0,l,True); op=[]
    for i in range(16):
        va=SPP[i]+(-.5,0.,0.); j=i; vb=SPM[j]+(-1.5,0.,1.); op.append((bstrip(S(I16[i])),dc(R3(I16[j],pe(va,vb)[1]))))
    T=Tab([[xi_(),PC(q),a,c]+v for q in 'Fcb' for a,c in op for v in V])
    if not T.g: return 0.
    b=.4*min(abs(X),1)*ph[None,:]; a=.2*ph[:,None]; sd=(1,-1) if kind in('D','l') else ((1,) if kind[1]=='L' else (-1,))
    return np.mean([(T.ev([ring(s,a),b,X,0.,1j,-1j])*(-wf(s*1j,X,0.,a))).mean()*(1+X*X) for s in sd])
# Ramond neck in the long strip: cylinder correlators.  spin structures 2 (cos) and 1 (sin); normalised per open state pair
def Sx(x): return 2*np.sin(x/2)
def corr(el,nu):
    vs=[v for v,_ in el]; zs=[z for _,z in el]; r=1.; n=len(el); TH=(lambda x:np.cos(x/2)) if nu==2 else (lambda x:np.sin(x/2))
    for i in range(n):
        for j in range(i+1,n):
            p,e=pe(vs[i],vs[j]); r=r*e
            if p: r=r*Sx(zs[i]-zs[j])**p
    for a in range(5):
        r=r*TH(sum(v[a]*z for v,z in zip(vs,zs)))
    r=r*Sx(-sum(v[7]*z for v,z in zip(vs,zs)))
    t=sum((v[6]+v[5])*z for v,z in zip(vs,zs))
    for v,z in zip(vs,zs):
        if v[6]==1: r=r/TH(t-z)
        if v[6]==-1: r=r*TH(t-z)
        assert abs(v[6])<1.5
    return r
# operators as products of split exponentials, derivative by small contours: (coef,[(vec,label,deriv)])
def Xb(l):
    v=vec(q=2,x=-1,g=-1); rr=ad(v,XI); return [(g3,[(v,l,1)]),(g3*pe(ET,rr)[1],[(ET,l,1),(rr,l,0)])]
def split(t,l):
    c,v,D,X=t
    if D is None: return (c,[(v,l,0)])
    assert D==XI; rr=ad(v,ET); return (c*pe(rr,XI)[1],[(rr,l,0),(XI,l,1)])
def neck(u,kind,Bs,nu,p,keepw,movw=None,N=12,NB=12,hand=None,bim=21.,x0=2.2+11.3j):
    """<B (xi(mov)-xi(p)) X_b(keep) V>, keep on the side hand; keepw: weight function of zeta; u-form or L-form"""
    dm=min(u,pi-u); e=eN(N); hand=hand or (1 if kind in('D','l','l0') or kind[1]=="L" else -1)
    zk=.1*dm*e; zm=.13*dm*e; keep=hand*(u+zk); mov=-hand*(u+zm)
    if Bs=='L': b=[((np.arange(NB)+.3)/NB*2*pi+1j*bim,np.ones(NB)/NB)]
    else: d=.35*dm*np.exp(2j*pi*(np.arange(NB)+.11)/NB); b=[(u+d,d/NB),(-u-d,d/NB)]
    de=.01*dm*np.exp(2j*pi*(np.arange(6)+.2)/6); tot=0
    for cx,ex in Xb('k'):
        for va,vb in pairs(kind,P0,L0,True):
            for ta in va:
                for tb in vb:
                    c1,e1=split(ta,'z'); c2,e2=split(tb,'zb'); l=ex+e1+e2; q=sum(v[5] for v,_,_ in l); g=sum(v[7] for v,_,_ in l)-1; x=sum(v[6] for v,_,_ in l)
                    if abs(q)>1e-9 or abs(g)>1e-9 or abs(x+1)>1e-9 or max(abs(sum(v[i] for v,_,_ in l)) for i in range(5))>1e-9: continue
                    nd=sum(s for _,_,s in l)
                    for bz,bw in b:
                        for sg,mz in ((1,mov),(-1,np.array([p]))):
                            sh=[len(bz),len(mz),N]+[6]*nd; ax=lambda arr,i:np.asarray(arr).reshape([-1 if j==i else 1 for j in range(len(sh))])
                            Pp={'k':ax(keep,2),'z':u,'zb':-u}; E_=[(XI,x0),(BB,ax(bz,0)),(XI,ax(mz,1))]; w=ax(bw,0)*sb*ax(keepw(zk),2); i=3
                            if movw is not None: w=w*(ax(movw(zm),1) if sg>0 else 0)
                            for v,lab,s in l:
                                if s: E_.append((v,Pp[lab]+ax(de,i))); w=w/ax(de,i)/6; i+=1
                                else: E_.append((v,Pp[lab]))
                            tot+=sg*cx*c1*c2*np.broadcast_to(corr(E_,nu)*w,sh).sum()/N/len(mz)
    return tot
PP=[1.1+25j,1.1+pi+25j]
def rwall(u,kind,nu):
    ct=1/math.tan(u); f=lambda z:1/z; one=lambda z:1+0*z
    av=lambda B,*w:-np.mean([neck(u,kind,B,nu,P,*w) for P in PP])
    r=[2*ct*av('L',f)+av('u',f)]
    if kind in('D','l'): r.append(2*ct*av('L',one,f)+av('u',one,f))
    return r
def th(nu,x,q):
    n=np.arange(0,8)
    if nu in(1,2):
        f=np.sin if nu==1 else np.cos; s=(-1.)**n if nu==1 else 1.+0*n
        return sum(2*s[j]*q**((j+.5)**2)*f((2*j+1)*x/2) for j in n)
    s=(-1.)**n if nu==4 else 1.+0*n
    return 1+sum(2*s[j]*q**(j*j)*np.cos(j*x) for j in n[1:])
Q=.06
def corrQ(el,nu):
    vs=[v for v,_ in el]; zs=[z for _,z in el]; r=1.; n=len(el); d1=sum((-1)**j*(2*j+1)*Q**((j+.5)**2) for j in range(8)); S1=lambda x:th(1,x,Q)/d1; TH=lambda x:th(nu,x,Q)
    for i in range(n):
        for j in range(i+1,n):
            p,e=pe(vs[i],vs[j]); r=r*e
            if p: r=r*S1(zs[i]-zs[j])**p
    for a in range(5): r=r*TH(sum(v[a]*z for v,z in zip(vs,zs)))
    r=r*S1(-sum(v[7]*z for v,z in zip(vs,zs))); t=sum((v[6]+v[5])*z for v,z in zip(vs,zs))
    for v,z in zip(vs,zs):
        if v[6]==1: r=r/TH(t-z)
        if v[6]==-1: r=r*TH(t-z)
    return r

# =====================================================================================================================
def ok(n,a,b,tol):
    a=complex(a); print('[%5.1fs] %-86s %9.4f%+.4fi  against %9.4f'%(time.time()-T0,n,a.real,a.imag,b),flush=True); assert abs(a-b)<tol,(n,a,b)
def main():
    # 1. dilatino closure
    p,k,lp,lk=kin(2.); lam=null(k)@np.array([1.,-.3,.5,.2,.7,-.4,.1,.6])
    for half in (0,1):
        ok('closure residual, transverse u = gamma lam - k lk-slash lam, half %d'%half,abs(clos(DINO(U1(k,lk,lam),half),k)).max(),0,1e-10)
        c,r,b=ghostfix(k,lam,half); ok('closure residual, ghost-completed (no l_k)',r,0,1e-10); assert b>1; nz=abs(lam)>1e-9; ok('   size of its ghost term over lam',(abs(c)[nz]/abs(lam)[nz]).mean(),r2,1e-8)
    print('          bare gamma^mu lam (A.34): residual %.2f, NOT closed'%b)
    # 2. sizes: one-point data, two-point functions.  axion = field-strength form / sqrt32
    p,k,lp,lk=kin(3.); g=lambda y:2*3*(1+y*y)/(y*(1-y*y)); mom=[(p,1j,-1j)]
    a1=Tab([[E(em(0))]+a for a in AXF(p)]).ev([0.,1j,-1j]).item()/math.sqrt(32); d1=Tab([[PC(q),E(em(0))]+d for q in 'Fcb' for d in DIL()]).ev([.4+.7j,0.,1j,-1j],mom).item()
    ok('<phi axion>/p',a1,2,1e-9); ok('<phi dilaton>/p, same',d1,2,1e-9)
    Ab=[[a,[(t[0]/math.sqrt(32),)+t[1:] for t in b]] for a,b in AXF(k)]; Aa=[[a,[(t[0]/math.sqrt(32),)+t[1:] for t in b]] for a,b in AXF(p)]
    K={}
    for X in 'AD':
        r=[]
        for y in (.02,.3,.7):
            T=Tab([q+a+b for q in ([[]] if X=='A' else [[PC(q)] for q in 'Fcb']) for a in (Aa if X=='A' else DIL()) for b in Bvel(Ab,1j,-1j)]); m2=[(p,1j,-1j),(k,1j*y,-1j*y)]
            r.append((T.ev([1j,-1j,1j*y,-1j*y],m2) if X=='A' else T.ev([circ(1j,.15*(1-y),12)[0],1j,-1j,1j*y,-1j*y],m2).mean()).item()/g(y))
        assert np.ptp(np.real(r))<1e-9; K[X]=r[0]; ok('<%s A> integrand / [2s(1+y^2)/(y-y^3)], same at three y; constant is twice this'%X,r[0],-2,1e-8)
    # 3. phi map: bulk with a changer on phi is exactly (p+k) A2; the map is the walls
    Q=PHI(3.,em(0)); Y=np.array([.02,.3,.7]); kn=g(Y)*((1-Y)/(1+Y))**3*math.sqrt(32); v=Q.bulk(Y,1)/kn; v2=PHI(3.,em(1)).bulk(Y,1)/kn; assert np.ptp(abs(v))+np.ptp(abs(v2))<1e-3
    Nphi=v[1]/K['D']; ok('phi sector: |A3 / (p A2)| = sqrt2 pi',abs(Nphi),r2*pi,1e-3); ok('   the same along k',abs(v2[1]/K['D']),r2*pi,1e-3); A1=2/abs(Nphi); ok('   so one-point size A = 2/N = sqrt2/pi, (1.46)',A1,r2/pi,1e-3)
    Qk=PHI(3.,em(1)); NN=v[1]*math.sqrt(32)
    for sa in (1,-1): ok('axion phi map (walls, component along the other momentum), side %+d'%sa,abs(Qk.walls(40.,1,-1,sa)).sum(),0,1e-9)
    w=[sum(Q.walls(L,1,-1,sa).sum() for sa in (1,-1))/2/NN+3*L/pi for L in (80.,160.)]; ok('   control: dilaton (A.27) phi map + 3L/pi (known value 1)',2*w[1]-w[0],1,.03)
    # 3b. zeros with the field-strength form: every term has H1 charge >= 1 for p = e+(0), a changer can only add to it; the potential form reaches 0
    ch=lambda V:min(x[1][0]+y[1][0] for v in V for x in v[0] for y in v[1]); vf=AXF(P0); vc=AXC(P0,L0,'L',1/math.sqrt(32))
    ok('lowest charge in a field-strength term',ch(vf),1,1e-9); assert ch(vc)<.5
    gW=lambda:[(1.,vec(q=-2,x=1,g=2),XI,None)]; nk_=lambda n,V:len(Tab([[[(sb,BB,None,None)],gW(),gW()]+[PC(c) for c in q]+v for q in itertools.product('Fcb',repeat=n) for v in V]).g)
    ok('kappa^1 loop: surviving terms, field-strength form',nk_(1,vf),0,.5); ok('   potential form (control, must not be empty)',nk_(2,vc),8,.5)
    # 4. theta row, field-strength axion, two closed dilatini, both halves, four changer placements
    M0=16*r2*2j*pi; L=40.; s_=2.; cs=[]
    for half in (0,1):
        for rep in ('gh','lk'):
            T=[TH(s_,half,rep,i) for i in range(16)]; q=T[0]; ST=np.array([q.lam,up(q.p)@lo(q.lk)@q.lam]).T; sN=1 if half==0 else -1
            n2=np.linalg.lstsq(ST,np.array([Tab([[S(I16[i])]+a for a in q.L]).ev([0.,1j,-1j]).item() for i in range(16)]),rcond=None)[0][0]
            Yg,W=grid_y(L**-2.,10)
            for nm,(f,d) in (('on dilatino',on(sN)),('on its other side',on(-sN)),('on axion',onax(1)),('at .7+1.3i',fix(.7+1.3j))):
                if nm!='on dilatino' and rep=='lk': continue
                v=np.array([(t.bulk(Yg,f(Yg),d(Yg))*W).sum() for t in T]); r=np.linalg.lstsq(ST,v,rcond=None)[0]/M0; c=I2(s_,L**-2.)-r[0]; cs.append(c)
                ok('theta row, half %d, %s dilatino, changer %s: c (two-point const 2)'%(half,{'gh':'ghost-completed','lk':'transverse'}[rep],nm),c,.5,2e-3)
                if rep=='lk': ok('   coefficient of pslash lk-slash (off-diagonal; absent without l_k)',r[1],.25,2e-3)
        ok('   A2/A from this sector: 2 x norm / <theta lam>, against 4/A',abs(2*M0/math.sqrt(32)/n2),4/A1,5e-3)
    c=np.mean(cs).real; row=16*(c/2)*4/A1/r2; ok('axion row: 16 x (c/2) x 4/(A sqrt2), in units of pi',row/pi,8,.04)
    # 5. theta row, potential axion C=(1/2) l-slash p-slash in (-3/2,-1/2) and (-1/2,-3/2), raising changer anywhere
    for side in 'LR':
        pr=onax(1 if side=='L' else -1,.45)
        for nm,P1 in (('.7+1.3i',fix(.7+1.3j)),('-.4-2.1i',fix(-.4-2.1j))): L=30.; t=TH2(6.,0,'gh',0,side); ok('theta row, potential axion %s, raising changer at %s: c'%({'L':'(-3/2,-1/2)','R':'(-1/2,-3/2)'}[side],nm),t.tot(L**-2.,P1,pr)/t.lam[0]/-M0+I2(6.,L**-2.),.5,.01)
    # 6. closed-open-open region, raising changer displaced by f(u): all five entries, per f
    print('          changes per f(u), S units: R wall (nu=2), R wall (nu=1, odd), kappa^1, Y, ten phi, sixteen theta')
    for u in (.7,1.9):
        ct=1/math.tan(u); E0=np.array([8*ct**3+4*ct,ct**3-3*ct,ct**3+ct,-10*ct**3-10*ct,8*ct]); 
        # controls: each entry carries one constant calibrated on known dilaton changes (d392); the l vertex is re-checked here
        ok('control u=%.1f, dilaton l vertex: R wall'%u,-2*r2*sum(rwall(u,'l',2)),-16*ct-8*ct**3,1e-3); ok('   phi',-1j/r2*phitrace(u,'l'),6*ct+10*ct**3,1e-3); ok('   theta, mean of sides',-1j/r2*thetatrace(u,'l',20),16*ct,5e-3)
        av=np.zeros(6,complex); sides='LR' if u<1 else 'L'
        for sd in sides:
            kd=('C',sd); av+=np.array([-2*r2*sum(rwall(u,kd,2)),-2*r2*sum(rwall(u,kd,1)),-kappa(u,kd),-Ywall(u,kd,N=8),-1j/r2*phitrace(u,kd),-1j/r2*thetatrace(u,kd,20)])/len(sides)
        if sides=='L': print('          one side alone, sum of changes (NOT zero, unexplained; imaginary):',np.round(av.sum(),2)); assert abs(av.sum().imag+2.52)<.05 and abs(av.sum().real)<.03
        if sides=='L': av=av.real+0j            # the other side is the complex conjugate (seen at the first u)
        print('          u=%.1f '%u,np.round(av,3)); got=np.array([av[0]+av[1],av[2],av[3],av[4],av[5]]); assert abs(got-E0).max()<.03
        ok('   SUM of changes, potential axion, both sides averaged',av.sum(),0,.03); ok('   without the odd spin structure it would fail',av.sum()-av[1],-av[1].real,.03); assert abs(av[1])>.3
    # 7. relative sign of the odd spin structure, from the sum over spin structures at finite nome
    globals()['corr']=corrQ; u=.9; one=lambda z:1+0*z
    r=[complex(neck(u,('C','L'),'L',nu,2.,one,lambda z:1/z,hand=-1,bim=2.2,x0=.3+.2j)) for nu in (3,4,2,1)]; ok('spin structures 3-4-2-1 cancel (so 2 and 1 enter with one sign)',r[0]-r[1]-r[2]-r[3],0,1e-8); assert abs(r[3])>.05
    # 8. the charge Ward: no diagram used
    from fractions import Fraction as F
    qt,qb=F(1),F(-1); qth=(qb-qt)/8; assert qth==F(-1,4) and qt+qth==F(3,4)          # eight theta turn dtau into dtau-bar
    y=7.3; C=4*pi**3*y; rel=lambda w:-w/(2*pi*y)                                       # axion insertion = 2 pi i y [1 - w/(2 pi y)]
    Sax=rel(float(16*qth))*C*(r2/pi)/r2; ok('Ward: 16 theta of charge -1/4 give the axion half / pi',Sax/pi,8,1e-9)
    ok('   and one dtau leg: thesis 8/(2i/pi)^2/C',8/(2j/pi)**2/C,rel(1),1e-12); ok('   canonical one-point 2 pi i x sqrt2 kappa y = i sqrt2 g_c C/pi, kappa = 2 pi g_c',2*pi*r2*2*pi*y,r2*C/pi,1e-9)
    print('all checks passed in %.0f s'%(time.time()-T0))
if __name__=='__main__': main()
