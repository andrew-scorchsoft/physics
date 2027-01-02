#!/usr/bin/env python3
"""Finite disc <closed state, dilatino, theta> with BRST-closed vertices, in several picture choices (PHYSICAL-DISC.md).
Claude Opus 5.6, 1 January 2027.  Engine: BLIND-RWALL's free-field one (doubled plane, large Hilbert space, explicit spin-field Wick rule),
repaired (closed dilatino, all 16 components kept) and extended (changer on the dilatino or comoving with theta, ghost-completed dilatino).
Pictures: D+,D- changer on the dilaton (z=+i,-i); L+,L- on the dilatino (z=+iy,-iy); T on theta; S averaged round the open strip.
Column structures: 1, l_p-slash p-slash, p-slash l_k-slash, l_p-slash l_k-slash.  Numbers are in units 8 pi i, leading term -2 I.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1'); os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np, itertools, cmath, math
pi=math.pi
def psgn(s):
    return (-1)**sum(s[i]>s[j] for i in range(len(s)) for j in range(i+1,len(s)))
def gammas16():
    X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.+0j,-1]);Y=np.array([[0,-1j],[1j,0]]);P=dict(I=np.eye(2),X=X,Y=Y,Z=Z)
    def kr(n):
        r=np.eye(1)
        for c in n:r=np.kron(r,P[c])
        return np.real(r)
    M={n:kr(n) for n in map(''.join,itertools.product('IXYZ',repeat=4)) if n.count('Y')%2==0 and n!='IIII'}
    def grow(cur,c):
        if len(cur)==9:return cur
        for i,n in enumerate(c):
            r=grow(cur+[n],[m for m in c[i+1:] if np.allclose(M[m]@M[n]+M[n]@M[m],0)])
            if r:return r
    g=[M[n].astype(complex) for n in grow([],list(M))]
    return np.array(g+[1j*np.eye(16)]),np.array(g+[-1j*np.eye(16)])
up,lo=gammas16()
sl=lambda v,g:np.tensordot(v,g,1)
class Kin:
    """p,k null; L=l_p, M=l_k null references; row spinor lam with lam kslash=0"""
    def __init__(s,seed,pk,mode='phys'):
        r=np.random.default_rng(seed)
        def null(c=None,val=None):
            a=r.normal(size=10)+1j*r.normal(size=10);a[9]=np.sqrt(-np.sum(a[:9]**2)+0j);return a
        s.k=null();s.p=null();s.p=s.p*(pk/(s.p@s.k))
        def dual(q):
            while 1:
                a=null()
                if abs(a@q)>1.5*np.linalg.norm(q)/3: return a/(a@q)
        build(s,s.p,s.k,dual(s.p),dual(s.k),r,mode)
    def project(s,v):
        c=np.linalg.lstsq(s.S,v,rcond=None)[0];return c,np.linalg.norm(s.S@c-v)/np.linalg.norm(v)
def build(s,p,k,L,M,r,mode):
    s.p,s.k,s.L,s.M=p,k,L,M
    s.pk=s.p@s.k
    s.lam=sl(s.k,up)@(r.normal(size=16)+0j); s.lam/=np.abs(s.lam).max()
    assert np.allclose(sl(s.k,lo)@s.lam,0)
    s.lk=s.L@s.k; s.kl=s.M@s.p; s.mode=mode
    # row polarisation u_{l a}
    bare=np.einsum('b,lba->la',s.lam,lo)
    s.u=bare.copy()
    if mode=='phys': s.u=bare-np.outer(s.k,s.lam@sl(s.M,lo))
    s.AS={1:np.einsum('la,mab->lmb',s.u,up)}
    b3=np.einsum('la,mab,nbc,rcd->lmnrd',s.u,up,lo,up,optimize=True); A=0
    for q in itertools.permutations(range(3)): A=A+psgn(q)/6*np.transpose(b3,(0,)+tuple(1+i for i in q)+(4,))
    s.AS[3]=A
    # chirality-flipped spin field (ghost part of the l_k-free vertex): no 'l' index
    g2=np.einsum('a,mab,nbc->mnc',s.lam,lo,up); s.AG={0:s.lam,2:(g2-np.swapaxes(g2,0,1))/2}
    s.pol={'eta':np.eye(10)/8**.5,'eps':(np.eye(10)-np.outer(s.L,s.p)-np.outer(s.p,s.L))/8**.5,'epk':(np.eye(10)-np.outer(s.M,s.k)-np.outer(s.k,s.M))/8**.5}
    s.vec={'p':s.p,'k':s.k}; s.cache={}
    fm=sl(k,lo);b3=np.einsum('ab,mac,ncd,rdb->mnr',fm,up,lo,up,optimize=True);A=0
    for q in itertools.permutations(range(3)): A=A+psgn(q)/6*np.transpose(b3,q)
    s.AX={1:np.einsum('ab,mab->m',fm,up)[:,None]*np.ones(16),3:A[...,None]*np.ones(16)}
    la=s.lam;f=lambda a,b:la@sl(a,lo)@sl(b,up)
    # column structures 1, lp p, p lk, lp lk  <-> row 1, p lp, lk p, lk lp
    s.S=np.array([la,f(s.p,s.L),f(s.M,s.p),f(s.M,s.L)]).T
    return s
def matchings(idx):
    if not idx: yield 1,(),();return
    a=idx[0];rest=idx[1:]
    for sg,pr,un in matchings(rest): yield sg,pr,(a,)+un
    for j in range(len(rest)):
        for sg,pr,un in matchings(rest[:j]+rest[j+1:]): yield sg*(-1)**j,((a,rest[j]),)+pr,un
_MT={n:list(matchings(tuple(range(n)))) for n in range(8)}
def scalar(K,lab,tens,pr,un,sp,key):
    kk=(lab,key,pr,un,sp)
    if kk in K.cache:return K.cache[kk]
    m={l:l for l in lab}
    def find(l):
        while m[l]!=l:l=m[l]
        return l
    loops=1
    for a,b in pr:
        x,y=find(lab[a]),find(lab[b])
        if x==y:loops*=10
        else:m[x]=y
    ops=[A for A,_ in tens];subs=[''.join(find(l) for l in L) for _,L in tens];ul=''.join(find(lab[i]) for i in un);n=len(un)
    if sp is None: r=0 if n else (np.einsum(','.join(subs)+'->',*ops,optimize=True)*loops if ops else loops)
    elif n>3: r=0      # two symmetric labels among the free ones
    else:
        ops.append({'V':K.AS,'G':K.AG,'A':K.AX}[sp][n]*2**(-n/2)); subs.append((find('l') if sp=='V' else '')+ul+'Z')
        r=(np.einsum(','.join(subs)+'->Z',*ops,optimize=True)*loops).reshape(16,1)
        if np.max(abs(r))<1e-13:r=0
    K.cache[kk]=r;return r
GR={'b':0,'c':1,'xi':2,'eta':3,'phi':4,'psi':5,'J':6,'sp':7,'sg':7,'sa':7}
def fer(x,y):
    r=1
    for A in (x,y):
        for i in range(len(A)):
            for j in range(i+1,len(A)): r=r*(A[i]-A[j])
    for a in x:
        for b in y: r=r/(a-b)
    return r
def corr(K,ops,mats,mom,x=None):
    L=[(GR[o[0]],0 if o[0]=='J' else (abs(o[1])%2 if o[0]=='phi' else 1),o) for o in ops];sg=1
    for i in range(len(L)):
        for j in range(len(L)-1-i):
            if L[j][0]>L[j+1][0]:
                if L[j][1] and L[j+1][1]:sg=-sg
                L[j],L[j+1]=L[j+1],L[j]
    g=[[l[2] for l in L if l[0]==kk] for kk in range(8)]
    bz,cz,xz,ez=[[o[1] for o in g[i]] for i in range(4)];ph=[(o[1],o[2]) for o in g[4]]
    sp=None;qt=-2
    if g[7]:
        # two spin fields; the one at 'a' is the dilatino's: 'sp' charge -1/2, 'sg' charge +1/2
        if g[7][0][0]=='sa': (_,a),(_,x)=g[7];sp='A';qt=-1     # axion: two spin fields contracted with slash(momentum)
        else:
            kind=[o[0] for o in g[7] if o[1] is not x]; a=[o[1] for o in g[7] if o[1] is not x][0]
            sp='V' if kind[0]=='sp' else 'G'; qt=-1 if sp=='V' else -2
    if len(cz)!=len(bz)+3 or len(xz)!=len(ez)+1 or sum(q for q,_ in ph)!=qt:return 0
    ps=[(o[1],o[2]) for o in g[5]];Js=[(o[1],o[2]) for o in g[6]];n=len(ps)
    if sp is None and n%2: return 0
    if sp and n%2!=(sp!='G'): return 0
    r=sg*fer(bz,cz)*fer(xz,ez)
    for i in range(len(ph)):
        for j in range(i+1,len(ph)): r=r*(ph[i][1]-ph[j][1])**(-ph[i][0]*ph[j][0])
    if sp:
        for q,z in ph:
            o=q%2; ea=(q-o)//2 if sp!='G' else (-q-o)//2; ex=(q-o)//2
            r=r*(z-a)**ea*(z-x)**ex
        G=lambda w,v:.5*((w-a)*(v-x)+(w-x)*(v-a))/(w-v)
    else: G=lambda w,v:1/(w-v)
    lab=tuple(l for l,_ in ps)
    if not Js:JL=[(1,[],'')]
    else:
        Kc=lambda P:[(nm,sum(s/(P-z) for (v,s,z) in mom if v==nm)) for nm in 'pk' if any(v==nm for v,_,_ in mom)]
        if len(Js)==2:
            JL=[(1/(Js[0][1]-Js[1][1])**2,[(np.eye(10),Js[0][0]+Js[1][0])],'d')]
            for n1,c1 in Kc(Js[0][1]):
                for n2,c2 in Kc(Js[1][1]):JL.append((c1*c2,[(K.vec[n1],Js[0][0]),(K.vec[n2],Js[1][0])],n1+n2))
        else: JL=[(c1,[(K.vec[n1],Js[0][0])],n1) for n1,c1 in Kc(Js[0][1])]
    tot=0;Gc={}
    for sgn,pr,un in _MT[n]:
        if sp is None and un:continue
        fx=None
        for c,T,key in JL:
            sc=scalar(K,lab,T+[(K.pol[nm],L_) for L_,nm in mats],pr,un,sp,(key,tuple(mats)))
            if isinstance(sc,int) and sc==0:continue
            if fx is None:
                fx=sgn
                for i,j in pr:
                    if (i,j) not in Gc:Gc[i,j]=G(ps[i][1],ps[j][1])
                    fx=fx*Gc[i,j]
                if sp: fx=fx*(x-a)**((len(un)-3)//2 if sp!='G' else (len(un)-2)//2)
            tot=tot+fx*c*sc
    return r*tot
# ---- operators.  Positions may be arrays; h is the finite-difference step (order 8 stencil)
S8=[(1/280,-4),(-4/105,-3),(1/5,-2),(-4/5,-1),(4/5,1),(-1/5,2),(4/105,3),(-1/280,4)]
S4=[(1/12,-2),(-2/3,-1),(2/3,1),(-1/12,2)]
def der(f,z,h,S=S4):return [(c/h,f(z+k*h)) for c,k in S]
def X3(P,h,S=S4): return [(c,[('b',P)]+o+[('phi',2,P)]) for c,o in der(lambda z:[('eta',z)],P,h,S)]+der(lambda z:[('b',z),('eta',z),('phi',2,z)],P,h,S)
def Xop(P,l,h,tag=(),S=S4): return X3(P,h,S)+[(c,[('c',P)+tag]+o) for c,o in der(lambda z:[('xi',z)],P,h,S)]+[(1,[('phi',1,P),('psi',l,P),('J',l,P)])]
GC=1/8**.5
def VD(z0,rep,A='m',B='n',h=1e-3,S=S4,g=(1,1)):
    """dilaton: [(coef,ops,[(letters,pol)])]; rep 'l','lk' (polarisation) or '0' (A.27)"""
    zb=-z0;cs=[('c',z0),('c',zb)]
    r=[(1,cs+[('phi',-1,z0),('psi',A,z0),('phi',-1,zb),('psi',B,zb)],[(A+B,{'l':'eps','lk':'epk','0':'eta'}[rep])])]
    if rep=='0':
        for c,o in der(lambda z:[('xi',z)],z0,h,S): r.append((-c*GC*g[0],cs+[('phi',-2,z0)]+o+[('eta',zb)],[]))
        for c,o in der(lambda z:[('xi',z)],zb,h,S): r.append((c*GC*g[1],cs+[('eta',z0),('phi',-2,zb)]+o,[]))
    return r
def VL(y,x,side,g=None,h=1e-3,S=S4):
    """dilatino half (psi side at side*iy) and theta at x.  g: coefficient of the ghost completion (vertex b)"""
    zp=1j*y*side;zs=-zp;cs=[('c',1j*y),('c',-1j*y)];th=[('c',x,'T'),('sp',x)]
    r=[(1,cs+[('phi',-1,zp),('psi','l',zp),('sp',zs)]+th)]
    if g is not None:
        for c,o in der(lambda z:[('xi',z)],zp,h*y,S): r.append((c*g,cs+[('phi',-2,zp)]+o+[('eta',zs),('sg',zs)]+th))
    return r
def circD(y,s,eps,n):
    o=[]
    for j in range(n):
        D=eps*cmath.exp(2j*pi*(j+.5)/n);o.append((1/n,s*1j*y*(1+D)/(1-D),eps*y))
    return o

X0=.77+.31j
odd=lambda o:not(o[0]=='J' or (o[0]=='phi' and o[1]%2==0))
def bact(ops,start,f):
    """derivation from the left over ops[start:]: f(op)-> coefficient for removing that c"""
    out=[];sg=1
    for j in range(start,len(ops)):
        o=ops[j]
        if o[0]=='c':
            c=f(o)
            if c is not None: out.append((sg*c,ops[:j]+ops[j+1:]))
        if odd(o): sg=-sg
    return out
MOM=lambda y:[('p',1,1j),('p',-1,-1j),('k',1,1j*y),('k',-1,-1j*y)]
def place(spec,y,x,n,eps):
    """changer positions on a circle, shape (nx,n).  D+-: dilaton; L+-: dilatino; T: theta; S: open strip.  weights 1/n"""
    t=np.exp(2j*pi*(np.arange(n)+.5)/n);a,s=spec[0],(1 if spec[1:]!='-' else -1);x=x[:,None]
    if a in 'DL':
        yy=1. if a=='D' else y; return (s*1j*yy*(1+eps*t)/(1-eps*t))+0*x,eps*yy
    if a=='T':
        r=.15*np.minimum(np.abs(x-1j*y),.5); return x+r*t,.25*y
    r=y**.75;return r*t+0*x,r*.3
def Bx(ops,start):return bact(ops,start,lambda o:1 if (len(o)>2 and o[2]=='T') else None)
def By(ops,start,y):return bact(ops,start,lambda o:(o[1]/y if ((len(o)>2 and o[2]=='L') or (len(o)==2 and np.ndim(o[1])==0 and abs(abs(o[1])-y)<1e-13*max(1,y))) else None))
def eps_for(y):return .08*min((1-y)/(1+y),.5)
def tag(sp): return ('T',) if sp[0]=='T' else ('L',) if sp[0]=='L' else ('X',)
HF=.01
def bulk(K,y,x,side,rep,specs,g=None,n=8,e=None):
    """x-density (16,nx) of <xi0 By Bx X X V_D V_lam V_th>"""
    e=e or eps_for(y);V=VD(1j,rep,h=5e-4,S=S4);nx=len(x);n2=n+(specs[0][0]==specs[1][0])
    P1,h1=place(specs[0],y,x,n,e);P2,h2=place(specs[1],y,x,n2,e*.8)
    P1=np.repeat(P1,n2,axis=1).ravel();P2=np.tile(P2,(1,n)).ravel();X_=np.repeat(x,n*n2)
    W=VL(y,X_,side,g,h=5e-4,S=S4);tot=np.zeros((16,len(X_)),complex)
    for c1,o1 in Xop(P1,'r',h1*HF*3,tag(specs[0])):
        for c2,o2 in Xop(P2,'s',h2*HF*3,tag(specs[1])):
            if sum(o[1] for o in o1+o2 if o[0]=='phi') not in(0,2):continue
            for cv,ov,mt in V:
                for cl,ol in W:
                    ops=[('xi',X0)]+o1+o2+ov+ol
                    for a,oa in Bx(ops,1):
                        for b,ob in By(oa,1,y):
                            r=corr(K,ob,mt,MOM(y),X_)
                            if not(isinstance(r,int)):tot+=c1*c2*cv*cl*a*b*r
    return tot.reshape(16,nx,-1).mean(2)
def om1(K,y,x,side,rep,keep,src,dst,g=None,n=8,ns=12,e=None):
    """x-density of <xi0 Bx [xi(src)-xi(dst)] X(keep) V V V>"""
    e=e or eps_for(y);V=VD(1j,rep,h=5e-4,S=S4);nx=len(x);out=0
    P1,h1=place(keep,y,x,n,e)
    for sg,sp in ((1,src),(-1,dst)):
        n2=ns if sp[0]=='S' else n
        P2,_=place(sp,y,x,n2,e*.8);p1=np.repeat(P1,n2,axis=1).ravel();p2=np.tile(P2,(1,n)).ravel();X_=np.repeat(x,n*n2)
        W=VL(y,X_,side,g,h=5e-4,S=S4);tot=np.zeros((16,len(X_)),complex)
        for c1,o1 in Xop(p1,'r',h1*HF*3,tag(keep)):
            for cv,ov,mt in V:
                for cl,ol in W:
                    for a,oa in Bx([('xi',X0),('xi',p2)]+o1+ov+ol,1):
                        r=corr(K,oa,mt,MOM(y),X_)
                        if not(isinstance(r,int)):tot+=c1*cv*cl*a*r
        out=out+sg*tot.reshape(16,nx,-1).mean(2)
    return out
def xgrid(s,n):
    th=(np.arange(n)+.5)*pi/n-pi/2;return s*np.tan(th),s/np.cos(th)**2*pi/n
def gl(a,b,n):
    t,w=np.polynomial.legendre.leggauss(n);return .5*(b-a)*t+.5*(a+b),.5*(b-a)*w
def xset(y0,inner):
    r=y0**.5
    if inner:
        u0=np.arcsinh(r/y0);t,w=gl(-u0,u0,int(16+10*u0));return y0*np.sinh(t),y0*np.cosh(t)*w
    t,w=gl(np.log(r),0,24);x=np.exp(t);wx=x*w;X=np.concatenate([x,1/x]);W=np.concatenate([wx,wx/x**2])
    return np.concatenate([X,-X]),np.concatenate([W,W])
def integ(K,f,x,w): return (f*w).sum(1)

def soft(seed,s0,mode='phys'):
    """order-one vectors with p.k=s0"""
    K=Kin.__new__(Kin);r=np.random.default_rng(seed)
    def null():
        a=r.normal(size=10)+1j*r.normal(size=10);a[9]=np.sqrt(-np.sum(a[:9]**2)+0j);return a
    p=null();k=null()
    for _ in range(60):
        k=k+np.linalg.lstsq(np.array([2*k,p]),-np.array([k@k,k@p-s0]),rcond=None)[0]
    def dual(q):
        while 1:
            a=null()
            if abs(a@q)>3:return a/(a@q)
    return build(K,p,k,dual(p),dual(k),r,mode)

def wall(K,rep,side,keep,src,din,dout,y0s=(1e-4,4e-5,1e-5),g=None,n=6,ns=10):
    """minus int Omega_1 over the edge y=y0; returns (in,out) each as (inv,const) from a/y0+b+c sqrt(y0)"""
    r=[]
    for inner,dst in ((True,din),(False,dout)):
        if dst==src: r.append((0*K.lam[:4],0*K.lam[:4]));continue
        v=[]
        for y0 in y0s:
            x,w=xset(y0,inner);v.append(K.project(-integ(K,om1(K,y0,x,side,rep,keep,src,dst,g,n,ns),x,w))[0])
        M=np.array([[1/y,1,y**.5] for y in y0s]);c=np.linalg.solve(M,np.array(v));r.append((c[0],c[1]))
    return r

def kap(z,h):
    return [(a*b,[('c',z,'K')]+o+[('phi',-2,z)]+q) for a,o in der(lambda w:[('c',w)],z,h,S8) for b,q in der(lambda w:[('xi',w)],z,h,S8)]
BIG=1e5
def kinetic(K):
    """<kappa|Q|kappa>"""
    t=0;n=12
    for j in range(n):
        z=1.3*np.exp(2j*pi*(j+.5)/n)
        for ce,oe in der(lambda w:[('eta',w)],z,.03,S8):
            for a,oa in kap(BIG,BIG*.03):
                for b,ob in kap(0.,.03): t+=-ce*a*b*z/n*corr(K,[('xi',X0)]+oa+[('b',z),('eta',z)]+oe+[('phi',2,z)]+ob,[],[])
    return t
def kD(K,rep,sp,n=8):
    """<xi0 X(D+-) V_D kappa(0)>"""
    t=0;P,h=place(sp,1.,np.zeros(1),n,.1)
    for c1,o1 in X3(P.ravel(),h*.03,S8):
        for cv,ov,mt in VD(1j,rep,h=5e-4,S=S4):
            for b,ob in kap(0.,.03):t+=np.mean(c1*cv*b*corr(K,[('xi',X0)]+o1+ov+ob,mt,[]))
    return t
def kLT(K,side,sp,g=None,n=8,nx=40):
    """int dx <xi0 kappa(inf) Bx X(L+-) V_lam V_th>, dilatino at i, principal value at infinity"""
    x,w=xgrid(1.,nx);P,h=place(sp,1.,x,n,.1);P=P.ravel();X_=np.repeat(x,n);t=np.zeros((16,len(X_)),complex)
    for c1,o1 in X3(P,h*.03,S8):
        for cl,ol in VL(1.,X_,side,g,h=5e-4,S=S4):
            for b,ob in kap(BIG,BIG*.03):
                for a,oa in Bx([('xi',X0)]+ob+o1+ol,1+len(ob)):
                    r=corr(K,oa,[],[('k',1,1j),('k',-1,-1j)],X_)
                    if not isinstance(r,int):t+=c1*b*a*cl*r
    return K.project((t.reshape(16,nx,-1).mean(2)*w).sum(1))
def two(K,y,rp,rk,sp,sk,n=7):
    """<xi0 By X(sp) X(sk) V_p(i) V_k(iy)>; rk='A' is the axion (one changer only, on the dilaton)"""
    e=eps_for(y);z=np.zeros(1);tot=0;P1,h1=place(sp,y,z,n,e);Vp=VD(1j,rp,h=3e-3,S=S8)
    if rk=='A':
        for c1,o1 in Xop(P1.ravel(),'r',h1*.03,('X',),S8):
            for cv,ov,mt in Vp:
                for b,ob in By([('xi',X0)]+o1+ov+[('c',1j*y),('c',-1j*y),('sa',1j*y),('sa',-1j*y)],1,y):
                    r=corr(K,ob,mt,MOM(y))
                    if not isinstance(r,int):tot+=np.mean((c1*cv*b*r)[0])
        return tot
    P2,h2=place(sk,y,z,n+1,e*.8);P1=np.repeat(P1,n+1,axis=1).ravel();P2=np.tile(P2,(1,n)).ravel()
    Vk=[(c,[(o[0],o[1]*y)+o[2:] if o[0] in('c','eta','xi') else (o[0],o[1],o[2]*y) for o in ops],[('tv',q) for _,q in mt],len(mt)) for c,ops,mt in VD(1j,rk,h=3e-3,S=S8)]
    Vk=[(c if m else c/y,[(o[0],{'m':'t','n':'v'}[o[1]],o[2]) if o[0]=='psi' else o for o in ops],mt) for c,ops,mt,m in Vk]
    for c1,o1 in Xop(P1,'r',h1*.03,('X',),S8):
        for c2,o2 in Xop(P2,'s',h2*.03,('L',),S8):
            if sum(o[1] for o in o1+o2 if o[0]=='phi')!=2:continue
            for c3,o3,m3 in Vp:
                for c4,o4,m4 in Vk:
                    for b,ob in By([('xi',X0)]+o1+o2+o3+o4,1,y):
                        r=corr(K,ob,m3+m4,MOM(y));tot+=np.mean(c1*c2*c3*c4*b*r)
    return tot
NX=lambda y:int(17/np.arctanh(y**.5))+4
PWS={False:(-1,1),True:(-3,-1,1,3)}
def bas(y,pw):
    u=(1-y)/(1+y);J=(1+u)**2/2
    return J*np.array([u**n for n in pw]+[1/(1-u)-1/(1+u),1/(1-u)**2-1/(1+u)**2])
def finite(f,pk,pw,ys,hold=1):
    """fit f dy on the odd rational basis in u; returns s->0 finite part pieces"""
    v=np.array([f(y) for y in ys]);v=v.reshape(len(ys),-1);M=np.array([bas(y,pw) for y in ys]);sc=np.abs(v).max(1)
    n=len(ys)-hold;c=np.linalg.lstsq(M[:n]/sc[:n,None],v[:n]/sc[:n,None],rcond=None)[0];err=(np.abs(M@c-v).max(1)/sc).max()
    i=pw.index(-1);fin=c[i]/(2*pk)+sum(c[j]/(m+1) for j,m in enumerate(pw) if m!=-1)-c[-1]
    return dict(fin=fin,inv=c[-1]/2,contact=c[i]/(2*pk),log=c[-2]/(2*pk)-c[-1],err=err,c=c)
def three(K,rep,side,specs,g=None,n=7,big=False):
    pw=PWS[big];ys=(.3,.38,.47,.56,.66,.35)+((.25,.75) if big else ())
    def f(y):
        x,w=xgrid(y**.5,NX(y));return K.project(integ(K,bulk(K,y,x,side,rep,specs,g,n=n),x,w)/(8j*pi))[0]
    return finite(f,K.pk,pw,ys)
def four(z1,z2,z3,z4):
    G=np.einsum
    return -G('mab,mcd->abcd',up,up)/(2*(z1-z2)*(z2-z3)*(z2-z4)*(z3-z4))+G('mac,mbd->abcd',up,up)/(2*(z1-z3)*(z3-z2)*(z3-z4)*(z2-z4))-G('mad,mbc->abcd',up,up)/(2*(z1-z4)*(z4-z2)*(z4-z3)*(z2-z3))
S2_=np.einsum('rab,mbc->rmac',up,lo);SIG=(S2_-np.swapaxes(S2_,0,1))/2
def axM(K,y,x,side):
    """<A(p) lambda(k) theta(x)> x-density, changer coincident with the dilatino's NS side; Lorentz-current form"""
    zs=side*1j*y;f=sl(K.p,lo);ks=np.einsum('r,rmac->mac',K.k,SIG)
    pos=(1j,-1j,-zs,x);u=K.u
    # tensors T_i: four = sum_i w_i t_i
    E=np.einsum;t=(E('mab,mcd->abcd',up,up),E('mac,mbd->abcd',up,up),E('mad,mbc->abcd',up,up))
    out=0
    z1,z2,z3,z4=pos
    w=(-1/(2*(z1-z2)*(z2-z3)*(z2-z4)*(z3-z4)),1/(2*(z1-z3)*(z3-z2)*(z3-z4)*(z2-z4)),-1/(2*(z1-z4)*(z4-z2)*(z4-z3)*(z2-z3)))
    if 'axc' not in K.cache:
        F=[]
        for T in t:
            Kk=E('m,ma->a',K.p,u)
            F.append([E('abcd,ab,c->d',T,f,Kk,optimize=True),E('mac,cbef,ab,me->f',ks,T,f,u,optimize=True),E('mbc,acef,ab,me->f',ks,T,f,u,optimize=True),E('mec,abcf,ab,me->f',ks,T,f,u,optimize=True),E('mfc,abec,ab,me->f',ks,T,f,u,optimize=True)])
        K.cache['axc']=F
    F=K.cache['axc']
    for wi,Fi in zip(w,F):
        c=(1/(zs-1j)-1/(zs+1j))*Fi[0][:,None]
        for i,z in enumerate((1j,-1j,-zs,x)): c=c-.5/(zs-z)*side*Fi[i+1][:,None]
        out=out+wi*c
    return out*(1-y*y)
def axthree(K,side):
    def f(y):
        x,w=xgrid(y**.5,NX(y));return K.project(integ(K,axM(K,y,x,side),x,w)/(8j*pi))[0]
    return finite(f,K.pk,(-1,1),(.3,.38,.47,.56,.66,.35))

# ============================================================ checks
T0=__import__('time').time();say=lambda *a:print(*a,'[%.0fs]'%(__import__('time').time()-T0),flush=True)
np.set_printoptions(linewidth=150,suppress=True,precision=4)
U=8j*pi;G2=2**.5
def near(a,b,e):
    d=np.max(np.abs(np.asarray(a)-np.asarray(b)));assert d<e,(a,b);return d
# ---- 1. closure: BRST contour (eta e^phi psi.dX) round each vertex; residual / largest cancelling terms
def resid(K,V,probe,mom,x=None,n=40,r=.35):
    tot=0;mag=0;t=np.exp(2j*pi*(np.arange(n)+.5)/n)
    for c in (1j,-1j):
        P=c+r*t;w=r*t/n
        for cv,ov,mt in V:
            v=corr(K,[('xi',X0),('xi',-1.1+.6j)]+probe+[('eta',P),('phi',1,P),('psi','r',P),('J','r',P)]+ov,mt+[('q','q')],mom,x)
            if isinstance(v,int):continue
            v=np.sum(v*w*cv,axis=-1);tot=tot+v;mag=max(mag,np.max(np.abs(v)))
    return np.max(np.abs(tot)),mag
for seed in (1,2):
    K=Kin(seed,.37);B=Kin(seed,.37,'bare');q=np.random.default_rng(9).normal(size=10)+0j
    K.pol['q']=B.pol['q']=q;B.pol['eps']=np.eye(10)/8**.5
    mp=[('p',1,1j),('p',-1,-1j)];mk=[('k',1,1j),('k',-1,-1j)];pr=[('c',.3),('phi',-1,-.4),('psi','q',-.4)]
    bad=resid(B,VD(1j,'l'),pr,mp);rl=resid(K,VD(1j,'l'),pr,mp)[0]/bad[1]
    a=resid(K,VD(1j,'0',h=1e-2,S=S8),pr,mp);r0=a[0]/a[1];a=resid(K,VD(1j,'0',h=1e-2,S=S8,g=(1,-1)),pr,mp);rf=a[0]/a[1]
    assert rl<1e-10 and r0<1e-10 and rf>.1 and bad[0]/bad[1]>.1
    out=['dilaton l %.0e'%rl,'(A.27) %.0e'%r0,'[flipped ghost sign %.1f]'%rf]
    for side,nm in ((1,'NSR'),(-1,'RNS')):
        f=lambda KK,g=None:resid(KK,[(c,o,[]) for c,o in VL(1.,.2,side,g,h=1e-2,S=S8)],pr[1:],mk,x=.2)
        b=f(B);p_=f(K)[0]/b[1];c=f(B,G2);g_=c[0]/c[1];assert p_<1e-10 and g_<1e-10 and b[0]/b[1]>.1
        spin=np.abs(K.u@sl(K.k,up)).max();assert spin<1e-10;assert np.abs(B.u@sl(K.k,up)).max()>.1
        out.append('%s: with l_k %.0e, ghost-completed %.0e, bare %.1f'%(nm,p_,g_,b[0]/b[1]))
    assert np.abs(sl(K.p,lo)@sl(K.p,up)).max()<1e-10
    assert abs(np.einsum('la,lac->c',K.u,up)-8*K.lam).max()<1e-10 and abs(np.einsum('la,lac->c',B.u,up)-10*K.lam).max()<1e-10
    say('1. closure residuals, kinematics',seed,':',*out)
# ---- 2. bulk + vertical + kappa^1, every picture
S0=(.02,.04);KK={m:[soft(4,s,m) for s in S0] for m in ('phys','bare')}
def bulkfin(rep,side,sp,g=None,mode='phys',seedK=None):
    o=[];L=[];c=[];ks=seedK or KK[mode]
    for K in ks:
        r=three(K,rep,side,sp,g,n=6 if rep=='0' else 7,big=(sp[1]==('L-' if side==1 else 'L+')));assert r['err']<2e-4,(rep,sp,r['err'])
        v=r['fin']*side
        if rep=='l':v[0]+=K.lk          # strip the -l_p.k term
        o.append(v);L.append([r['log'][0].real*side,r['inv'][0].real*side]);c.append(r['contact']*side)
    e=lambda a:2*a[0]-a[1]
    return e(o),e(np.array(L)),e(c)
def wl(rep,side,sp,prop,g=None,mode='phys'):
    K=KK[mode][0];a=wall(K,rep,side,sp[0],sp[1],prop,'S',g=g);return side*(a[0][1]+a[1][1])/U,side*((a[0][0]+a[1][0])/U)[0].real
k0=kinetic(KK['phys'][0]);near(k0,-2,1e-5)
def kx(rep,side,d,prop,g=None,mode='phys'):
    K=KK[mode][0];c,_=kLT(K,side,prop,g);return side*kD(K,rep,d)*c/k0/U
TAB={};PICS=[('D+','D-'),('D-','D+'),('D+','L+'),('D-','L+'),('D+','T'),('D-','T'),('D+','L-')]
print('2. NSR half. columns: 1 [the -l_p.k of the l vertex removed], lp p, p lk, lp lk')
def row(rep,side,sp,g=None,prop=None,show=True):
    prop=prop or ('L+' if side==1 else 'L-')
    if sp[1]==('L-' if side==1 else 'L+'):prop=sp[1]
    b,L,c=bulkfin(rep,side,sp,g,'bare' if g else 'phys');w,wi=wl(rep,side,sp,prop,g,'bare' if g else 'phys');k=kx(rep,side,sp[0],prop,g,'bare' if g else 'phys')
    tot=b+w+k;want=np.array([-1.5,.25 if rep=='l' else 0,0 if g else -.25,0]);near(tot,want,.02);near(L[1]+wi,0,2e-3)
    if show:say('  ',{'l':'l     ','0':'(A.27)'}[rep],'NSR' if side==1 else 'RNS','b' if g else 'a',sp,'bulk',b.real,'+%.1f/y0'%abs(L[1]),'| walls',w.real.round(3)[0],'| kappa',k.real.round(3)[0],'| total',tot.real)
    return b,w,k,tot,c
for sp in PICS: TAB['l',sp]=row('l',1,sp)
for sp in (('D+','D-'),('D+','L+'),('D-','T')): TAB['0',sp]=row('0',1,sp)
for sp in (('D+','D-'),('D+','L-'),('D-','T')): row('l',-1,sp)
for sp in (('D+','D-'),('D+','L+')): row('l',1,sp,G2)
print('   pole coefficient s/(1-y^2) -> finite contact at y=1, by picture (scalar, lp p):',[(k[0],k[1],np.round(v[4].real[:2]+[KK['phys'][0].lk.real if k[0]=='l' else 0,0],2)) for k,v in TAB.items()])
# axion: one changer; moving it changes nothing (phi charge -3 once it is replaced by xi(a)-xi(b)), so bulk is everything
for side in (1,-1):
    o=[axthree(K,side) for K in KK['phys']];n=o[0]['log'][0]/-2;tA=(2*o[0]['fin']-o[1]['fin'])/n;near(tA,[-1.5,0,-.25,0],1e-3);assert o[0]['err']<1e-9
say('   axion, both halves: total',tA.real)
# second kinematic point
K2=[soft(7,s) for s in S0];b,_,_=bulkfin('l',1,('D+','L+'),None,'phys',K2);near(b+np.array([1,0,0,0]),[-1.5,.25,-.25,0],.02);say('   second kinematic point agrees')
# ---- 3. what the bare vertex did
def rawlog(sp,mode):
    b,L,_=bulkfin('l',1,sp,None,mode);return L[0]/-2*8
n1=[rawlog(sp,'bare') for sp in (('D+','D-'),('D+','L+'))];n2=[rawlog(sp,'phys') for sp in (('D+','D-'),('D+','L+'))]
near(n1,[10,8],1e-2);near(n2,[8,8],1e-2)
K=KK['bare'][0];b=three(K,'l',1,('D+','D-'))['fin']*.8;b[0]+=K.lk;p_=three(KK['phys'][0],'l',1,('D+','D-'))['fin'];p_[0]+=K.lk
say('3. strength of the log term: bare',np.round(n1,3),'closed',np.round(n2,3),'for changers (D+,D-),(D+,L+)');near(b[:2],p_[:2],1e-3);near(b[2:],0,1e-6)
say('   bare bulk/10',b.real,' closed bulk/8',p_.real)
o=[]
for d,t in (('D+',-1.25),('D-',-1.75)):
    b,_,_=bulkfin('l',1,(d,'L+'),None,'bare');w,_=wl('l',1,(d,'L+'),'L+',None,'bare');v=(b+w+kx('l',1,d,'L+',None,'bare'))[0].real;near(v,t,.01);o.append(v)
say('   bare vertex, one changer on the dilatino: totals',np.round(o,3),'(closed: -1.5 both) -> l row',[round(4*(8+4*v)+4,1) for v in o],'pi instead of 12 pi')
# ---- 4. two-point functions, same pictures, kappa^1 included; unit: log term normalised to I
ys=(.24,.31,.39,.47,.56,.65,.74,.43);PW=(-5,-3,-1,1,3);o=[]
for K in KK['phys']: o.append([finite(lambda y:two(K,y,'l','lk','D+','L+',n=7),K.pk,PW,ys)['fin'][0]/4,K.lk,K.kl])
o=2*np.array(o[0])-np.array(o[1]);ex=kD(KK['phys'][0],'l','D+')*kD(KK['phys'][0],'l','D+')/k0/4;c11=o[0]-(o[1]+o[2])/2+ex;near(c11,1,2e-3)
K=Kin(3,.3);y=.4;v=K.pk;X=(1+y*y)/y;cc=[-448+704*v,-672+576*v,-336-16*v,-56-64*v,16*v,8*v]
near(two(K,y,'0','0','D+','L+',n=6)/(sum(cc[j]*X**j for j in range(6))*((1-y*y)/y)/(X*X-4)**3/y),1,1e-3)   # BLIND-RWALL's closed form, constant I+1
for r_,l_ in (('0',0),('l',K.lk)): near(two(K,y,r_,'A','D+',None)/(-32*K.pk),(1+y*y)/(y*(1-y*y))+l_/(1-y*y),1e-6)
say('4. two-point: <DD> = I + (lp.k+lk.p)/2 [l], I [(A.27)]; <D axion> = I + lp.k/2 [l], I; constant',c11.real)
# ---- 5. theta map.  T3/(-2) - A2(X,dtau'), A2 averaged over the two halves of dtau'; column matrices, K-slash lam = 0
K=Kin(5,.37);P,L,M=[sl(a,lo) for a in (K.p,K.L,K.M)];Pu,Lu,Mu=[sl(a,up) for a in (K.p,K.L,K.M)];one=np.eye(16)
LP,PL,PM,MP=L@Pu,P@Lu,P@Mu,M@Pu
def rho(rep):
    t3=-1.5*one-.25*PM+((.25*LP-K.lk*one) if rep=='l' else 0);a2=(1+(K.lk/2 if rep=='l' else 0)+K.kl/4)*one;return -8*(t3/-2-a2)
near(rho('l'),2*one+LP+MP,1e-10);near(rho('0'),2*one+MP,1e-10)
row_=lambda m:np.trace(m).real/4       # S/pi of one half of dtau
S_th={'l':row_(rho('l')-MP),'0':row_(rho('0')-MP),'A':row_(rho('0')-MP)};near([S_th[k] for k in 'l0A'],[12,8,8],1e-9)
say('5. theta map in S units /pi: l',S_th['l'],' (A.27)',S_th['0'],' axion',S_th['A'])
# ---- 6. source change lam -> (1+g X N)lam
rg=np.random.default_rng(3);Kx,Kh=rho('l')/8,0*one;h=1e-5
jac=lambda a,b:(np.log(np.linalg.det(one+h*a))-np.log(np.linalg.det(one+h*b)))/h
j0=jac(Kx,Kh)
for _ in range(5):
    N=rg.normal(size=(16,16))*.3;near(jac(Kx+N,Kh+N),j0,2e-3);assert abs(jac(Kx+N,Kh)-j0-np.trace(N))<2e-3
res={n:row_(2*one+LP-m) for n,m in (('nothing',0*one),('lp p',LP),('p lp',-PL),('1/2[lp,p]',(LP-PL)/2))}
near([res[k] for k in res],[12,8,16,12],1e-9)
# closed tree with a cancelled propagator: -J (1/K) (K N) lam = -J N lam, so W + tree is fixed
say('6. change W only, removing',res,'; W and W-hat together: 12 for any matrix')
# ---- 7. gauge identity and ledger (S entries as (pi, lambda-tilde); non-theta entries quoted, see the note)
A=-2/pi;gap=-2/A;near(gap,pi,1e-12)                      # leg i: A^(N-2)*2*l_i.(-p_i) + A^(N-1) S_l = A^(N-1) S_0
led={'l':dict(wall=(-8,16),kappa=(-1,2),Y=(0,2),phi=(4,-20),thD=(S_th['l'],0),thA=(S_th['A'],0),c=2),
     '0':dict(wall=(-8,24),kappa=(-1,3),Y=(-1,3),phi=(10,-30),thD=(S_th['0'],0),thA=(S_th['A'],0),c=0)}
S={k:np.sum([v for n,v in d.items() if n!='c'],axis=0) for k,d in led.items()}
near(S['l'],[15,0],1e-9);near(S['0'],[16,0],1e-9);near((S['0']-S['l'])[0],gap/pi,1e-9)
a1={k:(led[k]['c']/2+S[k][0])/128 for k in S};near(list(a1.values()),[1/8,1/8],1e-12)
say('7. S/pi',{k:float(v[0]) for k,v in S.items()},'a1',a1,'; with 16 instead of 12: S0-Sl =',float((S['0']-S['l'])[0]-4),'pi')
# ---- 8. added after sections 1-7 were frozen: D401's finite-point and collar numbers, predicted by the forms above
import os
_s=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'check_blind_rwall.py')).read()
_s=_s[:_s.index("    # dilaton bulk")]+"\n    return dict(lam=lam,k=k,p=p,ell=ell,pk=pk,lo=lo,up=up,sl=sl,ellk=ellk)\n"
_n={};exec(_s,_n);_d=_n['disc_part']();_l,_sl,_lo,_up=_d['lam'],_d['sl'],_d['lo'],_d['up']
_q=np.zeros(10,complex);_q[0]=1;_q[1]=1j;_q=_q/np.sum(_q*_d['k']);_y=.4;_ix=[0,7,13];_pk=_d['pk']
_QP=(_l@_sl(_q,_lo)@_sl(_d['p'],_up)/_l)[_ix];_LP=(_l@_sl(_d['ell'],_lo)@_sl(_d['p'],_up)/_l)[_ix]
_t2=1.5*(1-_y**2)/_y**2+2*_pk*((1+_y**2)/(_y*(1-_y**2))-1/(1-_y**2))-_pk/(1-_y**2)*_QP
_t1=(1-_y**2)/_y**2-_pk/(1-_y**2)*(4*_d['ellk']+_LP+_QP)
_e=[np.max(abs(_t2-np.array([9.36880182-.37285768j,9.81428545-.22834881j,8.28518187+3.32562615j]))),
    np.max(abs(_t1-np.array([-38.89716029+67.00646282j,-39.82830919+65.55661888j,-19.42147076+54.18841659j])))]
assert max(_e)<1e-7
for _sq in (.02,.04):
    _K=soft(4,_sq);_c=three(_K,'l',1,('D+','D-'))['contact'];assert np.max(abs(_c+np.array([_K.lk,0,0,0])-np.array([-.5,.25,-.25,0])))<1e-6
say('8. D401 finite-point values from my bulk forms: max difference (A.27), l',_e,'; collar -1/2+lp p/4-p lk/4 = its -(LP+QP)/4')
print('all checks pass')
