#!/usr/bin/env python3
"""The phi rule (2.15): discs with two dilatons and zero, one or two phi zero modes, and the direct Jacobian (PHI-RULE.md).
Claude Opus 5.6, 1 January 2027.  Ghost contractions, changer averages, closure test and the y fit are REUSED from check_map_rule.py
(only the part above its first physics check is executed).  The matter part is new: Wick pairings with exact index contraction
instead of the spin-field lattice, and it is tested against that lattice below.
phi vertex c zeta.psi e^-phi with zeta^2=0.  Closed strings at +-i (momentum p) and +-iy (momentum k).  T_n = disc / (-2 pi i k.zeta)^n.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, itertools, time
_src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'check_map_rule.py')).read().split('# ---- 2. the same engine')[0]
exec(_src)      # runs the BRST closure test for the dilaton vertices (residual below 1e-10)

METR=np.zeros((10,10));
for i in range(10):METR[i,cj[i]]=1
# word ops: ghosts as in the reused engine; ('W',z,q,slot) = e^{q phi} psi_slot (slot None: no psi)
def par(o):return (o[2]%2+(o[3] is not None))%2 if o[0]=='W' else 1
_par0=parity
def parity(o):return par(o) if o[0]=='W' else _par0(o)      # By() of the reused engine looks this up
def gr(o):return 3 if o[0]=='W' else GR[o[0]]
def srt(w):
    k=[(gr(o),par(o)) for o in w];s=1
    for i in range(len(k)):
        for j in range(i+1,len(k)):
            if k[i][0]>k[j][0] and k[i][1] and k[j][1]:s=-s
    return s
_pm={}
def pm(n):
    if n not in _pm:
        def rec(l):
            if not l:yield 1,();return
            for j in range(1,len(l)):
                for sg,r in rec(l[1:j]+l[j+1:]):yield sg*(-1)**(j-1),((l[0],l[j]),)+r
        _pm[n]=list(rec(tuple(range(n))))
    return _pm[n]
def tcon(pr,tens):
    """contract tensors over a pairing of slots.  tens: list of (slots, array) ; slots are positions in psi order"""
    lab={}
    for c,(i,j) in enumerate(pr):lab[i]=2*c;lab[j]=2*c+1
    v=1.
    # chain walk
    where={s:(t,a) for t,(sl,_) in enumerate(tens) for a,s in enumerate(sl)};mate={}
    for i,j in pr:mate[i]=j;mate[j]=i
    used=set()
    for t,(sl,A) in enumerate(tens):
        if len(sl)==1 and t not in used:
            used.add(t);vec_=A;s=sl[0]
            while True:
                s2=mate[s];t2,a2=where[s2];used.add(t2);w=METR@vec_  # lower index
                S,B=tens[t2]
                if len(S)==1:v=v*(w@B);break
                vec_=(B.T@w) if a2==0 else (B@w);s=S[1-a2]
            if v==0:return 0.
    for t,(sl,A) in enumerate(tens):
        if t not in used:
            used.add(t);M=A;s0=sl[0];s=sl[1]
            while True:
                s2=mate[s]
                if s2==s0:v=v*np.trace(M@METR);break
                t2,a2=where[s2];used.add(t2);S,B=tens[t2];M=M@METR@(B if a2==0 else B.T);s=S[1-a2]
            if v==0:return 0.
    return v
_cache={}
def ev(w,tens):
    """value of one word; tens: list of (slots by name, array)"""
    bs=[o[1] for o in w if o[0]=='b'];cs=[o[1] for o in w if o[0]=='c']
    G=bcf(bs,cs)
    if G is None:return 0.
    Ws=[o for o in w if o[0]=='W']
    if sum(o[2] for o in Ws)!=-2:return 0.
    names=[o[3] for o in Ws if o[3] is not None];n=len(names)
    if n%2:return 0.
    pos={s:i for i,s in enumerate(names)};tt=[(tuple(pos[s] for s in sl),A) for sl,A in tens]
    z=[o[1] for o in Ws if o[3] is not None]
    key=(n,tuple((sl,A.tobytes()) for sl,A in tt))
    if key not in _cache:
        L=[]
        for sg,pr in pm(n):
            c=tcon(pr,tt)
            if abs(c)>1e-13:L.append((sg*c,pr))
        _cache[key]=L
    if not _cache[key]:return 0.
    X=etaxi([o for o in w if gr(o)==2])
    if X is None:return 0.
    # split (e psi)(e psi).. -> (e e ..)(psi psi ..)
    s=srt(w);np_=0
    for o in Ws:
        if o[2]%2 and np_%2:s=-s
        if o[3] is not None:np_+=1
    A=s*G*X
    for i in range(len(Ws)):
        for j in range(i+1,len(Ws)):
            e=-Ws[i][2]*Ws[j][2]
            if e:A=A*(Ws[i][1]-Ws[j][1])**e
    t=0.;inv={}
    for c,pr in _cache[key]:
        q=c
        for ij in pr:
            if ij not in inv:inv[ij]=1/(z[ij[0]]-z[ij[1]])
            q=q*inv[ij]
        t=t+q
    return A*t
# vertices: list of (coef, word, tens)
_n=itertools.count()
def VDw(z,rep,e_p,e_l,g2=(1,1)):
    a,b='v%d'%next(_n),'v%d'%next(_n)
    T=ETA-(np.outer(e_p,e_l)+np.outer(e_l,e_p) if rep=='l' else 0);cc=[('c',z),('c',-z)]
    V=[(1/R8,cc+[('W',z,-1,a),('W',-z,-1,b)],[((a,b),T.astype(complex))])]
    if rep=='0':
        V+=[(-g2[0]/R8,cc+[('W',z,-2,None),('dxi',z),('eta',-z)],[]),(g2[1]/R8,cc+[('eta',z),('W',-z,-2,None),('dxi',-z)],[])]
    return V
def pt(q,P,mom):
    """changer terms: (charge, coef, word, kind)"""
    K=1/(P-q.z0)+1/(P+q.z0)
    F=[(0,1.,[('c',P,q.leg),('dxi',P)],None),(2,1.,[('b',P),('deta',P),('W',P,2,None)],None),(2,K,[('b',P),('eta',P),('W',P,2,None)],None)]
    for v,zs in mom:
        f=sum(s/(P-z) for z,s in zs)
        F.append((1,f,None,v.astype(complex)))
    return F
def words(pcs,Ps,mom,need,slots):
    """expand product of changers with total charge need -> (coef, [word per changer], tens)"""
    T=[pt(q,P,mom) for q,P in zip(pcs,Ps)];n=len(pcs)
    for ch in itertools.product((0,1,2),repeat=n):
        if sum(ch)!=need:continue
        F2=[i for i in range(n) if ch[i]==1]
        oth=[i for i in range(n) if ch[i]!=1]
        for sel in itertools.product(*[[t for t in T[i] if t[0]==ch[i]] for i in oth]):
            c0=1.;ws=[None]*n
            for i,t in zip(oth,sel):c0=c0*t[1];ws[i]=t[2]
            for i in F2:ws[i]=[('W',Ps[i],1,slots[i])]
            def rec(l):
                if not l:yield 1.,[];return
                a=l[0]
                for t in T[a]:
                    if t[0]==1:
                        for c,te in rec(l[1:]):yield c*t[1],[((slots[a],),t[3])]+te
                for j in range(1,len(l)):
                    b=l[j]
                    for c,te in rec(l[1:j]+l[j+1:]):yield c/(Ps[a]-Ps[b])**2,[((slots[a],slots[b]),ETA)]+te
            for c,te in rec(F2):yield c0*c,ws,te
class Cfg:
    def __init__(s,y0,repp,repk,p,k,lp,lk,ze,c=1.,sp=1,sk=1,e=2e-2,n=5):
        s.y=y0;s.s=c*y0**.5;s.ze=np.asarray(ze,complex);s.p,s.k=p,k
        s.mom=[(p,[(1j,1),(-1j,-1)]),(k,[(1j*y0,1),(-1j*y0,-1)])]
        s.Vp=VDw(1j,repp,p,lp);s.Vk=VDw(1j*y0,repk,k,lk);s.n=n;s.e=e
        s.a=[PCO(1j*sp,'X',e,n),PCO(1j*y0*sk,'X',e,n)]           # bulk changers
        s.loc={'p':-1j*sp,'k':-1j*y0*sk}                          # where a phi's changer goes
        s.nu=-2j*pi*vd(s.ze,s.k+s.p)
    def zq(s,x):return sum(vd(s.ze,v)*sum(sg/(x-z) for z,sg in zs) for v,zs in s.mom)
    def dx(s,t,r,x):
        """xi(target circle) - xi(x);  target 'p','k'"""
        o=[] if t is None else [(1/8,'pt',w) for w in circ(s.loc[t],r,8)]
        return o+([(-1.,'pt',x)] if x is not None else [])
    def cor(s,xis,pcs,phis,chunk=40000):
        """<prod xi-differences  prod X(pcs)  prod phis  C_p C_k>, x arrays flat; phis: list (x array, has_c, slot)"""
        Ps,wt=pgrid(pcs);Ps=[P[:,None] for P in Ps];t=0
        ph=[];tz=[]
        for x,hc,sl in phis:
            if hc:ph.append(('c',x))
            ph.append(('W',x,-1,sl));tz.append(((sl,),s.ze))
        for cp,wp,tp in s.Vp:
            for ck,wk,tk in s.Vk:
                q=sum(o[2] for o in ph+wp+wk if o[0]=='W')
                for c,ws,te in words(pcs,Ps,s.mom,-2-q,['q%d'%i for i in range(len(pcs))]):
                    w=[('Dxi',d) for d in xis]+sum(ws,[])+ph+wp+wk
                    v=ev(w,tz+tp+tk+te)
                    if np.ndim(v) or v!=0:t=t+np.sum(c*cp*ck*v,axis=0)*wt
        return t
def nest(C,same):return ((C.e,C.e*.05),(C.e*.05,C.e)) if same else ((C.e,C.e),)
def kin0(AL=.37):return E(0),E(1),E(5)+E(6,AL),E(6)
gl=np.polynomial.legendre.leggauss
def pan1(lo,hi,n,per=1.6):
    t,w=gl(n);k=max(1,int(np.ceil(np.log(hi/lo)/per)));ed=np.linspace(np.log(lo),np.log(hi),k+1);X=[];W=[]
    for l_,h in zip(ed[:-1],ed[1:]):u=(h-l_)/2*t+(h+l_)/2;X.append(np.exp(u));W.append(np.exp(u)*w*(h-l_)/2)
    X=np.concatenate(X);W=np.concatenate(W);return np.concatenate([X,-X]),np.concatenate([W,W])
BIG=1e5
def side(C,t,L,n,cut=None):
    """points of a phi that sits on disc t: p: 1/L<|x|<BIG ; k: |x|/y<L"""
    c=1/L if cut is None else cut
    return pan1(c,BIG,n) if t=='p' else pan1(C.y/BIG,C.y/c,n)
def one_phi(C,L,n=8):
    o=[]
    for t in 'pk':
        x,w=side(C,t,L,n);x=x[None,:];o.append(np.sum(-C.cor([C.dx(t,C.e,x)],C.a,[(x,0,'f1')])*w)/C.nu)
    return o
def two_phi(C,L,al,n=6,pp=True):
    d=1/(L*al**2);out={}
    def reg(t1,t2,A,w1_,B,w2_,mask=None):
        a,b=[q.ravel() for q in np.meshgrid(A,B,indexing='ij')];ww=np.outer(w1_,w2_).ravel()
        if mask is not None:m=mask(a,b);a,b,ww=a[m],b[m],ww[m]
        r=[0,0]
        for i in range(0,len(a),4000):
            x1,x2,w=a[None,i:i+4000],b[None,i:i+4000],ww[i:i+4000]
            r[0]+=np.sum(-C.cor([C.dx(t1,C.e,x1)],C.a,[(x1,0,'f1')])*(-C.zq(x2))[0]*w)
            ns=nest(C,t1==t2)
            for r1,r2 in ns:r[1]+=np.sum(-C.cor([C.dx(t2,r2,x2)],C.a+[PCO(C.loc[t1],'X',r1,C.n+1)],[(x1,0,'f1'),(x2,0,'f2')])*w)/len(ns)
        return [q/C.nu**2 for q in r]
    for t1,t2 in ('pk','kp'):out[t1+t2]=reg(t1,t2,*side(C,t1,L,n),*side(C,t2,L,n+1))
    for t in ('pk' if pp else 'k'):
        inv=(lambda x:abs(x)) if t=='p' else (lambda x:C.y/abs(x))
        m=lambda a,b:np.maximum(inv(a),inv(b))>1/L
        def sd(nn):   # split at 1/L so that the mask follows panel edges
            a=side(C,t,L,nn);lo=pan1(d,1/L,nn) if t=='p' else pan1(C.y*L,C.y/d,nn);return np.concatenate([a[0],lo[0]]),np.concatenate([a[1],lo[1]])
        out[t+t]=reg(t,t,*sd(n),*sd(n+1),m)
    return out
def corB(C,xis,pcs,phis):
    """as Cfg.cor, with the y modulus stripped (B_y) and one factor for the changers on C_k, which move with y"""
    Ps,wt=pgrid(pcs);Ps=[P[:,None] for P in Ps];t=0;ph=[];tz=[]
    for x,hc,sl in phis:
        if hc:ph.append(('c',x))
        ph.append(('W',x,-1,sl));tz.append(((sl,),C.ze))
    for cp,wp,tp in C.Vp:
        for ck,wk,tk in C.Vk:
            q=sum(o[2] for o in ph+wp+wk if o[0]=='W')
            for c,ws,te in words(pcs,Ps,C.mom,-2-q,['q%d'%i for i in range(len(pcs))]):
                w=[('Dxi',d) for d in xis]+sum(ws,[])+ph+wp+wk
                for cb,wb in By(w,C.y):
                    v=ev(wb,tz+tp+tk+te)
                    if np.ndim(v) or not np.all(v==0):t=t+np.sum(c*cb*cp*ck*v,axis=0)*wt
    return t
def tail(rp,rk,kin,ze,L,sp=1,sk=1,delta=1e-4,n=8,big=2e5,nn=4):
    p,k,l,lk=kin;X,W=pan1(L,big,n);m=X>0;X,W=X[m],W[m];x2,w2_=pan1(1/L,BIG,n);tot=0
    for xx,ww in zip(X,W):
        y=delta/xx;C=Cfg(y,rp,rk,p,k,l,lk,ze,sp=sp,sk=sk,n=nn);C.a[1].leg='L'
        for sg in (1,-1):
            x1=np.full((1,len(x2)),sg*delta)
            for s3 in (1,-1):
                q=PCO(sg*delta*np.exp(1j*pi/3*s3),'N',1e-2,nn+1)
                v=corB(C,[C.dx('p',C.e,x2[None,:])],C.a+[q],[(x1,1,'f1'),(x2[None,:],0,'f2')])
                tot+=-sg*.5*np.sum(v*w2_)*delta/xx**2*ww
    return tot/C.nu**2
class K1:
    """one closed string at +-i, kappa^1 at 0 (point split), phis on the line"""
    def __init__(s,rep,k,l,ze,sk=1,e=2e-2,n=5,h=1e-4):
        s.y=1.;s.ze=np.asarray(ze,complex);s.k=k;s.mom=[(k,[(1j,1),(-1j,-1)])];s.Vp=[(1/h,[('c',-h/2),('c',h/2),('W',0.,-2,None),('dxi',0.)],[])];s.Vk=VDw(1j,rep,k,l)
        s.a=[PCO(1j*sk,'X',e,n)];s.loc={'k':-1j*sk};s.nu=-2j*pi*vd(s.ze,k);s.e=e;s.n=n
    zq=Cfg.zq;dx=Cfg.dx;cor=Cfg.cor
POOO=lambda x:[x*np.exp(1j*pi/3),x*np.exp(-1j*pi/3)]
def kap(rep,k,l,ze,sk,L,n=7):
    """kappa^1 - closed string discs with 0, 1, 2 phi, all changers on the closed string, divided by 2 sqrt2; and the one-phi end term"""
    C=K1(rep,k,l,ze,sk,n=6,h=1e-6);V0=np.sum(C.cor([],C.a,[]));b=PCO(C.loc['k'],'X',C.e,7);b2=PCO(C.loc['k'],'X',C.e*.01,6)
    x,w=pan1(1/L,BIG,n);V1=np.sum(C.cor([],C.a+[b],[(x[None,:],0,'f1')])*w)/C.nu;ed=0
    for sg in (1,-1):
        d=[(.5,'pt',q) for q in POOO(sg/L)]+[(-1/8,'pt',q) for q in circ(C.loc['k'],C.e,8)];ed+=-sg*np.sum(C.cor([d],C.a,[(np.array([[sg/L]]),1,'f1')]))/C.nu
    x2,w2_=pan1(1/L,BIG,n+1);A,B=[q.ravel() for q in np.meshgrid(x,x2,indexing='ij')];W=np.outer(w,w2_).ravel();V2=0
    for i in range(0,len(W),4000):V2+=np.sum(C.cor([],C.a+[b,b2],[(A[None,i:i+4000],0,'f1'),(B[None,i:i+4000],0,'f2')])*W[i:i+4000])/C.nu**2
    return np.real(np.array([V0,V1,ed,V2]))/8**.5
# ============================================================ run
p,k,l,lk=kin0();ze=E(6)+E(0,.7)          # p.k=0, l_p.k=.37, l_k.p=0, zeta.p=0, zeta.k=1, zeta.l_p=.7
def T0int(y,rp,rk,s,sk,n=6):
    p,k,l=kin(s);C=Cfg(y,rp,rk,p,k,l,lk,ze,sk=sk,e=.02*min((1-y)/(1+y)*2,1),n=n);C.a[1].leg='L';return np.sum(corB(C,[],C.a,[]))
# ---- A. momentum conservation: what the pair sum reduces to
rg=np.random.default_rng(1);N=7;K=rg.normal(size=(N,10));lg=rg.normal(size=(N,10));f=rg.normal(size=10);b_,b2_=.7,1.3
lg=np.array([l_/(l_@k_) for l_,k_ in zip(lg,K)]);e_=[np.eye(10)-np.outer(a,b)-np.outer(b,a) for a,b in zip(lg,K)]   # e phi; k.e.phi uses k^2=0 on shell
lin=sum(b_*(K[i]+K[j])@f+b2_*(K[j]@e_[i]@f+K[i]@e_[j]@f) for i in range(N) for j in range(i));P=K.sum(0)
near(lin,(N-1)*b_*P@f+b2_*sum((P-K[i])@e_[i]@f for i in range(N)),1e-9)          # the last piece, k_i e_i phi, is k_i^2 l_i.phi = 0 on shell
near([np.trace(q) for q in e_],8,1e-9)
K0=K-P/N;cs=sum((K0[i]@f)**2+(K0[j]@f)**2 for i in range(N) for j in range(i));cm=sum((K0[i]@f)*(K0[j]@f) for i in range(N) for j in range(i));one=sum((q@f)**2 for q in K0)
near(cs,(N-1)*one,1e-9);near(cm,-one/2,1e-9);say('A. at P=0: (k_i.phi)^2 terms sum to (N-1) X, (k_i.phi)(k_j.phi) terms to -X/2, X = sum (k_i.phi)^2 not 0: the first coefficient must vanish')
# ---- B. new matter engine against the spin-field lattice; Stokes signs
for rp,rk in (('l','l'),('0','l'),('0','0')):
    p3,k3,l3=kin(.3)
    for sk in (1,-1):near(T0int(.4,rp,rk,.3,sk),amp(VD(1j,rp,p3,l3),VD(.4j,rk,k3,lk),mom(p3,k3,.4),('D+','L'+'-+'[sk>0]),.4,[()],None,None)[()],1e-4*abs(T0int(.4,rp,rk,.3,sk)))
def clos(rp,x=.8,y=.3,h=1e-3):
    q1,q2=(-1j,.02),(x,.02);mk=lambda y:Cfg(y,rp,'l',p,k,l,lk,ze,n=6);X=lambda x:np.array([[x]])
    def O(q):C=mk(y);C.a[1].leg='L';return corB(C,[],C.a+[PCO(q[0],'X',q[1],7)],[(X(x),0,'f1')])[0]
    def Lm(x_,y,w):
        C=mk(y);d=C.dx('p',C.e,X(x_))
        if w=='x':return -C.cor([d],C.a,[(X(x_),0,'f1')])[0]
        C.a[1].leg='L';return corB(C,[d],C.a,[(X(x_),1,'f1')])[0]
    def att():         # the changer carried by phi moves with it: dP d xi(P) acting on c psi e^-phi
        C=mk(y);C.a[1].leg='L';d=[(sg*q/x/8/2e-4,'pt',q+sg*1e-4) for q in circ(*q2,8) for sg in (1,-1)]
        return corB(C,[d],C.a,[(X(x),1,'f1')])[0]
    return O(q1)-O(q2)-att(),(Lm(x+h,y,'y')-Lm(x-h,y,'y')-Lm(x,y+h,'x')+Lm(x,y-h,'x'))/2/h
for rp in 'l0':a,b=clos(rp);assert abs(a-b)<2e-3*abs(a),(a,b)
say('B. matter engine = lattice engine; moving the changer from phi to the closed string is d of the segment, sign included')
# ---- C. the e structure of the one-phi map: (p.k)(l_p.zeta) and (l_p.k)(p.zeta), which the trace 8 = 10-2 needs
def raw(rep,p,k,l,z,L):C=Cfg(1e-7,rep,'l',p,k,l,lk,z);n_=C.nu;C.nu=-2j*pi;return np.real(one_phi(C,L,10)[0])
for L in (16,64):
    s=.01;u=raw('l',p,E(5,s)+E(1),l,E(0)-E(6,s),L)/s;v=(raw('l',p,k,E(5)+E(6,.9),E(5),L)-raw('l',p,k,E(5)+E(6,.37),E(5),L))/.53;t=2/pi*np.arctan(L);near([u,v],t,2e-3)
    near(raw('0',p,E(5,s)+E(1),l,E(0)-E(6,s),L)/s,0,1e-3)
say('C. both coefficients +1 (%.3f, %.3f at L=64) as -k e_p zeta requires; (A.27): 0'%(u,v))
# ---- D. T_0, T_1, T_2
SS=(.02,.04)
def A2v(rp,rk,sk):
    ys=(.08,.12,.17,.23,.31,.41,.5,.2);r=[finite(ys,[T0int(y,rp,rk,s,sk) for y in ys],s,(-5,-3,-1,1,3))['fin'][0].real for s in SS];return 2*r[0]-r[1]
Ls=(16,64)
for rp,rk,sk in (('l','l',-1),('l','l',1),('0','l',-1)):
    a=A2v(rp,rk,sk);T={0:[],1:[],2:[]};sl={'l':4/pi,'0':6/pi}[rp]
    for L in Ls:
        C=Cfg(1e-8,rp,rk,p,k,l,lk,ze,sk=sk,n=4);o=np.real(one_phi(C,L));O={q:np.real(r) for q,r in two_phi(C,L,2,4,sk<0 and rp=='l').items()};O.setdefault('pp',[0,0])
        tl=np.real(tail(rp,rk,(p,k,l,lk),ze,L,sk=sk,n=4));kp=kap(rk,k,lk,ze,sk,L)*4          # other factor: <D(p) kappa> = + for the changer at +i
        near(tl,o[0]*(1-2/pi*np.arctan(L)),3e-3);near(O['pp'],0,2e-3);near(kp[2],0,1e-3)
        T[0].append(a+kp[0]);T[1].append(a+sum(o)+kp[1]);T[2].append(a+sum(sum(q) for q in O.values())+2*tl+kp[3])
        say('  ',{'l':'l     ','0':'(A.27)'}[rp],'sides %+d'%sk,'L=%d'%L,'| bulk %.3f | one phi: p wall %.3f, k wall %.3f, kappa %.3f | two phi: pk+kp %.3f, kk %.3f, pp %.3f, neck 2x%.4f, kappa %.3f'%(a,o[0],o[1],kp[1],sum(O['pk'])+sum(O['kp']),sum(O['kk']),sum(O['pp']),tl,kp[3]))
    ext=lambda v:(Ls[1]*v[1]-Ls[0]*v[0])/(Ls[1]-Ls[0]);T={n:np.array(v) for n,v in T.items()}
    A2=-4-(.74 if rp=='l' else 0);r0={'l':-1.,'0':-2.}[rp]                      # A_2 = -4 - 2 l_p.k for the l vertex
    near(ext(T[0]),A2,.02);near(ext(T[1]-sl*np.array(Ls)),A2+r0,.03);near(ext(T[2]-2*sl*np.array(Ls)),A2+2*r0,.03)
    D2=T[2]-2*T[1]+T[0];near(ext(D2),0,.03);s1,s2=[(T[n][1]-T[n][0])/(Ls[1]-Ls[0]) for n in (1,2)];assert abs(s2/(2*s1)-1)<.01
    say('D.',{'l':'l     ','0':'(A.27)'}[rp],'T0 %.3f  T1 %.3f %+.4f L  T2 %.3f %+.4f L'%(ext(T[0]),ext(T[1]-sl*np.array(Ls)),s1,ext(T[2]-2*sl*np.array(Ls)),s2),' predicted T2 %.2f %+.4f L ; T2-2T1+T0 = %s -> %.4f'%(A2+2*r0,2*sl,np.round(D2,4),ext(D2)))
print('all checks pass')
