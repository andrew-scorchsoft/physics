#!/usr/bin/env python3
"""Does the theta map act on every theta?  Disc with X (dilaton or axion), an NSNS three-form state G and two thetas (MAP-RULE.md).
Claude Opus 5.6, 1 January 2027.  New engine, not BLIND-RWALL's: psi, S and the phi ghost bosonised on the (5,1) lattice with cocycles,
bc and eta-xi by Wick's theorem in the small Hilbert space, theta integrals by the trapezoid rule on the whole boundary (principal value).
Conventions checked against the earlier notes: alpha'=2, doubled plane, picture changers averaged on |D|=const round each puncture.
Changers: D+,D- on X (z=+i,-i); L+,L- on G (z=+iy,-iy); S on a circle in the neck.  Vectors are 10 numbers on a null basis E_i.E_i*=1.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, itertools, time
T0=time.time()
from collections import defaultdict
pi=np.pi
# ---------- lattice for psi, S, phi with cocycles
met=np.array([1.]*5+[-1.])
Bm=np.array([[1,-1,0,0,0,0],[0,1,-1,0,0,0],[0,0,1,-1,0,0],[0,0,0,1,-1,0],[0,0,0,1,1,0],[.5]*5+[-.5]])
Gr=np.rint((Bm*met)@Bm.T).astype(int);Bi=np.linalg.inv(Bm)
Mc=np.array([[(Gr[i,j]+Gr[i,i]*Gr[j,j])%2 if i>j else 0 for j in range(6)] for i in range(6)])
_co={}
def co(v):
    if v not in _co:
        r=np.rint(np.array(v)@Bi);assert np.allclose(r,np.array(v)@Bi);_co[v]=r.astype(int)
    return _co[v]
_e={}
def eps(a,b):
    if (a,b) not in _e:_e[a,b]=1-2*int((co(a)@Mc@co(b))%2)
    return _e[a,b]
_d={}
def dot(a,b):
    if (a,b) not in _d:
        t=sum(m*x*y for m,x,y in zip(met,a,b));_d[a,b]=int(round(t));assert abs(t-round(t))<1e-9
    return _d[a,b]
vec=lambda w,q:tuple(float(x) for x in w)+(float(q),)
Sw=[s for s in itertools.product((.5,-.5),repeat=5) if np.prod(s)>0];SI={s:i for i,s in enumerate(Sw)}
S_=[vec(s,-.5) for s in Sw]
E5=np.eye(5);Vw=[tuple(x) for x in np.vstack([E5,-E5])];cj=[5,6,7,8,9,0,1,2,3,4]
Vm=[vec(w,-1) for w in Vw];Vp=[vec(w,1) for w in Vw];TWO=vec([0]*5,2)
cV=np.ones(10)
for i in range(5,10):cV[i]=-eps(Vm[i],Vm[cj[i]])          # e^-phi psi_i e^-phi psi_i* = -(z-w)^-2 e^-2phi
cP=np.array([cV[i]*eps(TWO,Vm[i]) for i in range(10)])
g=np.zeros((10,16,16))
for i in range(10):
    for a in range(16):
        for b in range(16):
            t=np.array(S_[a])+S_[b]+np.array(Vm[i])
            if np.allclose(t[:5],0):g[i,a,b]=eps(S_[a],S_[b])*eps(S_[a],Vm[i])*eps(S_[b],Vm[i])*cV[i]
# vectors are given by 10 coefficients on the null basis E_i, E_i.E_i*=1
vd=lambda a,b:sum(a[i]*b[cj[i]] for i in range(10))
gs=lambda v:np.tensordot(v,g,(0,0))
def E(i,c=1.):v=np.zeros(10,complex);v[i]=c;return v
def _gt():
    o=[]
    for i in range(5):
        p,m=g[i],g[i+5];A=(p+m)/2**.5;B=(p-m)/2**.5  # squares +1 and -1 (as vectors)
        Ai=np.linalg.inv(A);Bv=-np.linalg.inv(B);o.append((Ai,Bv))
    return np.array([(a+b)/2**.5 for a,b in o]+[(a-b)/2**.5 for a,b in o])
gt=_gt();gts=lambda v:np.tensordot(v,gt,(0,0))
_r=np.random.default_rng(0);_a,_b=_r.normal(size=10),_r.normal(size=10)
assert np.allclose(gs(_a)@gts(_b)+gs(_b)@gts(_a),2*vd(_a,_b)*np.eye(16)),'cliff'
# ---------- ghosts
def bcf(bs,cs):
    if len(cs)-len(bs)!=3:return None
    r=1.
    for L in (bs,cs):
        for i in range(len(L)):
            for j in range(i+1,len(L)):r=r*(L[i]-L[j])
    for b in bs:
        for c in cs:r=r/(b-c)
    return r
def cont(a,b):
    """contraction <a b>, a before b"""
    ea,eb=a[0] in('eta','deta'),b[0] in('eta','deta')
    if ea==eb:return None
    if ea:f,h,s=a,b,1
    else:f,h,s=b,a,-1
    k=1 if f[0]=='eta' else 2
    def d(z,w,n): # d_z^(k-1) d_w^n 1/(z-w)
        m=k-1+n;c={0:1,1:-1,2:2}[m]*(-1)**n;return c/(z-w)**(m+1)
    if h[0]=='dxi':return s*d(f[1],h[1],1)
    # Dxi: list of (coef, kind, pos)
    t=0.
    for c,kd,w in h[1]:
        if kd=='pt':t=t+c*d(f[1],w,0)
        else:t=t+c*np.where(np.abs(f[1])>w,d(f[1],0*f[1]+0j,0),0)      # mean over |w|=R
    return s*t
def etaxi(L):
    if not L:return 1.
    if len(L)%2:return None
    tot=None
    for j in range(1,len(L)):
        c=cont(L[0],L[j])
        if c is None:continue
        r=etaxi(L[1:j]+L[j+1:])
        if r is None:continue
        t=(-1)**(j-1)*c*r;tot=t if tot is None else tot+t
    return tot
GR={'b':0,'c':1,'eta':2,'deta':2,'dxi':2,'Dxi':2,'L':3}
def parity(o):return 1 if o[0]!='L' else dot(o[2],o[2])%2
def sortsign(w):
    """ghost/lattice reordering sign"""
    k=[(GR[o[0]],parity(o)) for o in w];s=1
    for i in range(len(k)):
        for j in range(i+1,len(k)):
            if k[i][0]>k[j][0] and k[i][1] and k[j][1]:s=-s
    return s
class Acc:
    """accumulates words; theta spinors S_a(x_i) sit at the right end.  val[(a,..)] = sum over P of A(P) prod f_i(P,x_i)"""
    def __init__(s,nP,nth):s.g=defaultdict(lambda:0.);s.nP=nP;s.nth=nth;s.pos={}
    def add(s,coef,w,ths):
        """w: word without thetas; ths: list of tuples of weight indices"""
        bs=[o[1] for o in w if o[0]=='b'];cs=[o[1] for o in w if o[0]=='c']
        G=bcf(bs,cs)
        if G is None:return
        X=etaxi([o for o in w if GR[o[0]]==2])
        if X is None:return
        L=[o for o in w if o[0]=='L'];tot=np.sum([o[2] for o in L],axis=0) if L else np.zeros(6)
        sg=sortsign(w)   # thetas at the far right never cross ghosts
        A=None
        for th in ths:
            tt=tot+sum((np.array(S_[a]) for a in th),np.zeros(6))
            if np.abs(tt[:5]).max()>1e-9 or abs(tt[5]+2)>1e-9:continue
            if A is None:
                A=coef*sg*G*X
                for i in range(len(L)):
                    for j in range(i+1,len(L)):
                        e=dot(L[i][2],L[j][2]);A=A*eps(L[i][2],L[j][2])
                        if e:A=A*(L[i][1]-L[j][1])**e
            s2=1;key=[]
            for t,a in enumerate(th):
                ex=defaultdict(int)
                for o in L:
                    s2*=eps(o[2],S_[a]);e=dot(o[2],S_[a])
                    if e:ex[id(o[1]) if isinstance(o[1],np.ndarray) else o[1]]+=e;s.pos[id(o[1]) if isinstance(o[1],np.ndarray) else o[1]]=o[1]
                key.append(tuple(sorted(((k,e) for k,e in ex.items() if e),key=str)))
            ee=0
            if len(th)==2:s2*=eps(S_[th[0]],S_[th[1]]);ee=dot(S_[th[0]],S_[th[1]])
            s.g[th,tuple(key),ee]=s.g[th,tuple(key),ee]+s2*A
    def done(s,xs,ws):
        """integrate over theta positions; xs list of grids (outer product), or paired points if ws is a single array"""
        if isinstance(ws,np.ndarray):
            out=defaultdict(complex)
            for (th,key,ee),A in s.g.items():
                r=np.broadcast_to(np.asarray(A,complex),(s.nP,))[:,None]*((xs[0]-xs[1])**float(ee)*ws)[None,:]
                for t in (0,1):
                    for k,e in key[t]:
                        p=s.pos[k];p=p[:,None] if isinstance(p,np.ndarray) else p;r=r*(p-xs[t][None,:])**e
                out[th]+=r.sum()
            return out
        out=defaultdict(complex);cache={}
        def f(t,key):
            if (t,key) not in cache:
                r=np.ones((s.nP,len(xs[t])),complex)
                for k,e in key:
                    p=s.pos[k];p=p[:,None] if isinstance(p,np.ndarray) else p;r=r*(p-xs[t][None,:])**e
                cache[t,key]=r*ws[t]
            return cache[t,key]
        for (th,key,ee),A in s.g.items():
            A=np.broadcast_to(np.asarray(A,complex),(s.nP,))
            if not th:out[th]+=A.sum()
            elif len(th)==1:out[th]+=(A[:,None]*f(0,key[0])).sum()
            else:
                C=(xs[0][:,None]-xs[1][None,:])**float(ee)
                out[th]+=np.sum(((A[:,None]*f(0,key[0])).T@f(1,key[1]))*C)
        return out
# ---------- vertices.  A vertex is a list (coef, word)
def NS2(z,T,sc=1.):
    """c cbar sum T_ij e^-phi psi_i(z) e^-phi psi_j(-z)"""
    return [(sc*T[i,j]*cV[i]*cV[j],[('c',z),('c',-z),('L',z,Vm[i]),('L',-z,Vm[j])]) for i in range(10) for j in range(10) if T[i,j]!=0]
ETA=np.zeros((10,10),complex)
for i in range(10):ETA[i,cj[i]]=1
R8=8**.5
def VD(z,rep,p,l,g2=(1,1)):
    T=ETA-(np.outer(p,l)+np.outer(l,p) if rep=='l' else 0);V=NS2(z,T,1/R8)
    if rep=='0':
        m2=vec([0]*5,-2);cc=[('c',z),('c',-z)]
        # -d xi e^-2phi (z) eta(-z), + eta(z) d xi e^-2phi(-z), order as check_physical_disc
        V+=[(-g2[0]/R8,cc+[('L',z,m2),('dxi',z),('eta',-z)]),(g2[1]/R8,cc+[('eta',z),('L',-z,m2),('dxi',-z)])]
    return V
def VA(z,p):
    f=gts(p);return [(f[a,b],[('c',z),('c',-z),('L',z,S_[a]),('L',-z,S_[b])]) for a in range(16) for b in range(16) if abs(f[a,b])>1e-12]
def VB(z,v,w):return NS2(z,np.outer(v,w)-np.outer(w,v))
def VLam(z,side,lam,k,lk):
    """NSR (side 1) half of the closed dilatino"""
    u=sum(np.outer(E(cj[i]),gt[i]@lam) for i in range(10))-np.outer(k,gts(lk)@lam)
    zp=side*z;cc=[('c',z),('c',-z)];o=[]
    for i in range(10):
        for a in range(16):
            if abs(u[i,a])>1e-12:
                A=('L',zp,Vm[i]);B=('L',-zp,S_[a]);o.append((u[i,a]*cV[i],cc+[A,B]))
    return o
def kapw(z,h=1e-4):return [(1/h,[('c',z-h/2),('c',z+h/2),('L',z,vec([0]*5,-2)),('dxi',z)])]
# ---------- changers
def circ(z0,e,n):
    D=e*np.exp(2j*pi*(np.arange(n)+.5)/n);return z0*(1+D)/(1-D)
class PCO:
    def __init__(s,z0,leg,e,n):s.z0=z0;s.leg=leg;s.e=e;s.n=n
def pgrid(pc):
    P=np.meshgrid(*[circ(q.z0,q.e,q.n) for q in pc],indexing='ij');return [p.ravel() for p in P],1/np.prod([q.n for q in pc])
def pterms(q,P,mom):
    """list of (charge, kind, coef, ops); mom list (vec,z,sign)"""
    F=[(0,'F1',1.,[('c',P,q.leg),('dxi',P)])]
    K=1/(P-q.z0)+1/(P+q.z0)
    F+=[(2,'F3',1.,[('b',P),('deta',P),('L',P,TWO)]),(2,'F3',K,[('b',P),('eta',P),('L',P,TWO)])]
    Q=[0.]*10
    for v,z,s in mom:
        for i in range(10):
            if v[i]!=0:Q[i]=Q[i]+v[i]*s/(P-z)
    F+=[(1,'F2',Q[i]*cP[i],[('L',P,Vp[i])]) for i in range(10) if isinstance(Q[i],np.ndarray)]
    return F
def pcowords(pc,Ps,mom,need):
    T=[pterms(q,P,mom) for q,P in zip(pc,Ps)];n=len(pc)
    for c in itertools.product(*T):
        if sum(t[0] for t in c)==need:
            co_=1.;w=[]
            for t in c:co_=co_*t[2];w=w+t[3]
            yield co_,w
    # double contractions
    for a in range(n):
        for b in range(a+1,n):
            rest=[T[j] if j not in(a,b) else [None] for j in range(n)]
            for c in itertools.product(*rest):
                if sum(t[0] for t in c if t)+2!=need:continue
                for i in range(10):
                    co_=1/(Ps[a]-Ps[b])**2*cP[i]*cP[cj[i]];w=[]
                    for j in range(n):
                        if j==a:w=w+[('L',Ps[a],Vp[i])]
                        elif j==b:w=w+[('L',Ps[b],Vp[cj[i]])]
                        else:co_=co_*c[j][2];w=w+c[j][3]
                    yield co_,w
def By(w,y):
    o=[];s=1
    for j,t in enumerate(w):
        if t[0]=='c':
            lg=(len(t)>2 and t[2]=='L') or (len(t)==2 and np.ndim(t[1])==0 and abs(abs(t[1])-y)<1e-13)
            if lg:o.append((s*t[1]/y,w[:j]+w[j+1:]))
        if parity(t):s=-s
    return o
def epsy(y):return .02*min((1-y)/(1+y),.5) if y<1 else .05
def mkp(names,y,n):
    """D+- on X at i, L+- on G at iy"""
    o=[];e=epsy(y);cnt={}
    for q in names:
        z=(1j if q[0]=='D' else 1j*y)*(1 if q[1]=='+' else -1);k=cnt.get(q,0);cnt[q]=k+1
        o.append(PCO(z,q[0],e*3*.08**k if names.count(q)>1 else e,(n+4 if names.count(q)>1 else n+(len(o)>0))))
    return o
def qcharge(V):
    w=V[0][1];return int(round(2*sum(t[2][5] for t in w if t[0]=='L')))
def amp(VX,VG,mom,names,y,ths,xs,ws,pre=None,strip=True,n=5):
    """<[By] or [pre] PCOs VX VG S S> ; pre: list of ops placed leftmost (kappa or Dxi words)"""
    pc=mkp(names,y,n);Ps,wt=pgrid(pc) if pc else ([np.zeros(1,complex)],1.)
    if not pc:Ps=[]
    A=Acc(len(Ps[0]) if Ps else 1,len(ths[0]))
    q=qcharge(VG)+(qcharge(VX) if VX else 0)-len(ths[0])+(2*pre[1] if pre else 0);need=(-4-q)//2
    VXx=VX or [(1.,[])]
    for c1,w1 in pcowords(pc,Ps,mom,need) if pc else ([(1.,[])] if need==0 else []):
        for cx,wx in VXx:
            for cg,wg in VG:
                w=w1+wx+wg
                for cb,wb in (By(w,y) if strip else [(1.,w)]):
                    if pre:
                        for c0,w0 in pre[0]:A.add(wt*c1*cx*cg*cb*c0,w0+wb,ths)
                    else:A.add(wt*c1*cx*cg*cb,wb,ths)
    return A.done(xs,ws)
def xg(s,n,off=.5):
    th=(np.arange(n)+off)*pi/n-pi/2;return s*np.tan(th),s/np.cos(th)**2*pi/n
NX=lambda y:2*int(7/np.arctanh(y**.5)+2)
def mom(p,k,y):return [(p,1j,1),(p,-1j,-1),(k,1j*y,1),(k,-1j*y,-1)]
def bulk(VX,VGf,p,k,names,y,ths,n=5):
    N=NX(y);a=xg(y**.5,N,.5);b=xg(y**.5,N,1.) if len(ths[0])>1 else a
    if len(ths[0])==2:
        b=(b[0][:-1],b[1][:-1]) # node at infinity added separately: density falls as 1/x^2, weight finite -> use offset .25/.75 instead
        a=xg(y**.5,N,.25);b=xg(y**.5,N,.75)
    return amp(VX,VGf(1j*y),mom(p,k,y),names,y,ths,[a[0],b[0]],[a[1],b[1]],n=n)
# ---------- y integral
def bas(y,pw):
    u=(1-y)/(1+y);J=(1+u)**2/2
    return J*np.array([u**m for m in pw]+[1/(1-u)-1/(1+u),1/(1-u)**2-1/(1+u)**2])
def finite(ys,v,pk,pw,hold=1):
    v=np.array(v);v=v.reshape(len(ys),-1);M=np.array([bas(y,pw) for y in ys]);sc=np.abs(v).max(1);n=len(ys)-hold;assert n>=len(pw)+2
    c=np.linalg.lstsq(M[:n]/sc[:n,None],v[:n]/sc[:n,None],rcond=None)[0];err=(np.abs(M@c-v).max(1)/sc).max()
    i=pw.index(-1);fin=c[i]/(2*pk)+sum(c[j]/(m+1) for j,m in enumerate(pw) if m!=-1)-c[-1]
    return dict(fin=fin,inv=c[-1]/2,contact=c[i]/(2*pk),log=c[-2]/(2*pk)-c[-1],err=err,c=c)

# ============================================================ kinematics and predictions
say=lambda *a:print(*a,'[%.0fs]'%(time.time()-T0),flush=True)
def near(a,b,e):
    d=np.max(np.abs(np.asarray(a)-np.asarray(b)));assert d<e,(a,b);return d
AL=.37
def kin(s):return E(0),E(5,s)+E(1),E(5)+E(6,AL)          # p, k, l_p:  p.k=s, l_p.p=1, l_p.k=AL
def pol(n,s):return E(2),{1:E(3),2:E(5),3:E(0)-E(6,s)}[n]  # b = v^w, both orthogonal to k; 1: p.b=0, 2: p.b not 0, 3: l_p.b not 0
def Hmat(k,v,w):
    f=lambda a,b,c:gs(a)@gts(b)@gs(c);return (f(k,v,w)+f(v,w,k)+f(w,k,v)-f(v,k,w)-f(k,w,v)-f(w,v,k))/6
def sector(k,v,w):
    H=Hmat(k,v,w);return [(a,b) for a in range(16) for b in range(a) if abs(H[a,b])>.1],H
def rmat(rep,p,l):return 2*np.eye(16)+(gs(l)@gts(p) if rep=='l' else 0)
def predict(rep,n):
    p,k,l=kin(0.);v,w=pol(n,0.);th,H=sector(k,v,w);r=rmat(rep,p,l);M=(-8-(4*AL if rep=='l' else 0))*H+r@H+H@r.T
    return (M[th[0]]/H[th[0]]).real
N2=pi**2/2**.5                         # strength of the log term with two thetas is -8 N2
# ---- 1. BRST contour
def resid(V,mm,probe,ths=((),),x=None,n=40,r=.35):
    tot=0;mag=0;t=np.exp(2j*pi*(np.arange(n)+.5)/n)
    for c in (1j,-1j):
        P=c+r*t;A={th:0 for th in ths}
        for cv,ov in V:
            Ac=Acc(n,len(ths[0]))
            for q,kd,cf,op in pterms(PCO(1j,'X',.1,1),P,mm):
                if kd=='F2':Ac.add(cf*cv*r*t/n,[('dxi',-1.1+.6j)]+probe+[('eta',P)]+op+ov,ths)
            m_=len(ths[0]);o=Ac.done(x,[np.ones(1)]*m_)
            z=np.array([o[th] for th in ths]);tot=tot+z;mag=max([mag]+[n*np.abs(A_).max() for A_ in Ac.g.values()])   # size of the integrand
    return np.abs(tot).max(),mag
def allres(V,mm,mode='NS'):
    a=m=0;pairs=[(i,j) for i in range(16) for j in range(i)]
    for i in range(1 if mode=='G' else 10):
        if mode=='G':r=resid(V,mm,[('c',.3)],pairs,[np.array([.2]),np.array([-.7])])      # probe: two thetas
        elif mode=='R':r=resid(V,mm,[('c',.3),('L',-.4,Vm[i])],[(j,) for j in range(16)],[np.array([.2])])
        else:r=resid(V,mm,[('c',.3),('L',-.4,Vm[i])])
        a=max(a,r[0]);m=max(m,r[1])
    return a/m
p,k,l=kin(.3);mp=[(p,1j,1),(p,-1j,-1)];mk=[(k,1j,1),(k,-1j,-1)];lk=E(6);out={}
out['dilaton l']=allres(VD(1j,'l',p,l),mp);out['dilaton (A.27)']=allres(VD(1j,'0',p,l),mp);out['axion']=np.abs(gs(p)@gts(p)).max()
for n in (1,2,3):out['G%d'%n]=allres(VB(1j,*pol(n,.3)),mk,'G')
lam=gs(k)@np.eye(16)[3];tt=[(i,) for i in range(16)]
out['dilatino']=allres(VLam(1j,1,lam,k,lk),mk,'R')
bad={'(A.27), a ghost sign flipped':allres(VD(1j,'0',p,l,(1,-1)),mp),'G not transverse':allres(VB(1j,E(2),E(5)+E(6)),mk,'G')}
assert max(out.values())<1e-10 and min(bad.values())>.1,(out,bad);say('1. closure, worst residual %.0e;'%max(out.values()),'must fail:',{a:round(float(b),2) for a,b in bad.items()})
# ---- 2. the same engine with no theta and one theta
SS=(.02,.04)
def extrap(f):
    o=[f(s) for s in SS];return 2*o[0]['fin']-o[1]['fin'],2*o[0]['log']-o[1]['log'],2*o[0]['inv']-o[1]['inv'],max(q['err'] for q in o)
kD={nm:amp(None,VD(1j,'0',*kin(0.)[::2]),[],(nm,),1.,[()],None,None,pre=(kapw(0.),-2),strip=False)[()].real for nm in ('D+','D-')};near([kD['D+'],kD['D-']],[8**.5,-8**.5],1e-5)
def zero(nm):
    ys=(.08,.12,.17,.23,.31,.41,.5,.2)
    def f(s):
        p,k,l=kin(s);return finite(ys,[bulk(VD(1j,'l',p,l),lambda z:VD(z,'l',k,lk),p,k,nm,y,[()])[()] for y in ys],s,(-5,-3,-1,1,3))
    f_,L,i,e=extrap(f);return f_[0].real,L[0].real
for nm in (('D+','L+'),('D+','L-')):
    b,L=zero(nm);near(L,-4,.02);t=b+.5*kD[nm[0]]*kD['D'+nm[1][1]]+2*AL;near(t,-4,.02)
    say('2. no theta, l vertex',nm,'bulk %.3f'%(b+2*AL),'kappa %+.0f'%(.5*kD[nm[0]]*kD['D'+nm[1][1]]),'total %.3f (one real field; twice this, -8, for tau\')'%t)
def one(nm):
    chi=sum((.6+.1*j)*np.eye(16)[SI[w_]] for j,w_ in enumerate([(.5,.5,.5,.5,.5),(-.5,-.5,.5,.5,.5),(-.5,.5,-.5,.5,.5),(.5,-.5,-.5,.5,.5)]));big=nm[1]=='L-';ys=(.3,.38,.47,.56,.66,.35)+((.25,.75) if big else ())
    def st(s):
        p,k,l=kin(s);lam=gs(k)@chi;return lam,np.array([lam,gs(l)@gts(p)@lam,gs(p)@gts(lk)@lam,gs(l)@gts(lk)@lam]).T
    def pr(r,S):v=np.array([r[t] for t in tt]);c=np.linalg.lstsq(S,v,rcond=None)[0];assert np.abs(S@c-v).max()<1e-7*np.abs(v).max();return c
    def f(s):
        p,k,l=kin(s);lam,S=st(s);return finite(ys,[pr(bulk(VD(1j,'l',p,l),lambda z:VLam(z,1,lam,k,lk),p,k,nm,y,tt),S) for y in ys],s,(-3,-1,1,3) if big else (-1,1))
    f_,L,i,e=extrap(f);n1=L[0]/-4;k=kin(0.)[1];lam,S=st(0.);x,w=xg(1.,40)
    K=pr(amp(None,VLam(1j,1,lam,k,lk),[(k,1j,1),(k,-1j,-1)],nm[1:],1.,tt,[x],[w],pre=(kapw(0.),-2),strip=False),S)
    return (f_/n1).real,(.5*kD[nm[0]]*K[0]/n1).real
for nm in (('D+','L+'),('D-','L+')):
    b,K=one(nm);near(b[0]+K+2*AL,-3,.02);near(b[1],.5,.01)
    say('   one theta, half a dilatino',nm,'bulk %.3f'%(b[0]+2*AL),'kappa %+.3f'%K,'total %.3f'%(b[0]+K+2*AL),'; lp-slash p-slash %.3f'%b[1])
# ---- 3. two thetas
def VX(rep,p,l):return VA(1j,p) if rep=='A' else VD(1j,rep,p,l)
YB=(.13,.19,.26,.34,.43,.53,.64,.3);PB=(-5,-3,-1,1,3)
def two(rep,n,nm,ys=YB,pw=PB,nn=5,SS_=SS):
    def f(s):
        p,k,l=kin(s);v,w=pol(n,s);th,H=sector(k,v,w);X=VX(rep,p,l)
        return finite(ys,[bulk(X,lambda z:VB(z,v,w),p,k,nm,y,th,n=nn)[th[0]]/H[th[0]]/N2 for y in ys],s,pw)
    f_,L,i,e=extrap(f);n_=L[0]/-8;return (f_[0]/n_).real,abs(n_),(i[0]/n_).real,e
say("3. two thetas: coefficient of theta G-slash theta, log term normalised to -8 p.k log.  Predictions:",{(r,n):round(predict(r,n),2) for r in '0Al' for n in (1,2,3)})
RES={}
def show(rep,n,nm,**kw):
    b,L,i,e=two(rep,n,nm,**kw);RES[rep,n,nm]=b;t=predict(rep,n);assert e<1e-5 and abs(i)<1e-4,(e,i);near(b,t,.03);say('  ',{'0':'(A.27)','A':'axion ','l':'l     '}[rep],'polarisation',n,nm,'%.4f  predicted %.2f'%(b,t))
for n in (1,2,3):show('A',n,('L+','L-'),ys=(.2,.3,.4,.5,.6,.35),pw=(-1,1))
show('A',1,('L+','L+'),ys=(.2,.3,.4,.5,.6,.35),pw=(-1,1))
show('0',1,('D+','L+','L-'));show('0',2,('D-','L+','L-'))
for n,d in ((1,'D+'),(1,'D-'),(2,'D+'),(3,'D-')):show('l',n,(d,'L+','L-'))
# both G changers on one side: bulk moves by -+16 and kappa^1, odd under D+ <-> D-, must undo it
YC=(.06,.09,.13,.18,.24,.31,.41,.15);o=[two('l',1,(d,'L+','L+'),ys=YC,nn=7) for d in ('D+','D-')];near(np.mean([q[0] for q in o]),predict('l',1),.03);near([q[0] for q in o],[predict('l',1)-16,predict('l',1)+16],.05)
say('   l      polarisation 1 (D+-,L+,L+) bulk',[round(q[0],3) for q in o],'mean %.4f'%np.mean([q[0] for q in o]))
# ---- 4. vertical segments at y=y0 (l vertex, polarisation 1)
def gl(a,b,n):t,w=np.polynomial.legendre.leggauss(n);return .5*(b-a)*t+.5*(a+b),.5*(b-a)*w
def inn(y0,d):u=np.arcsinh(y0**-.5);t,w=gl(-u,u,int(24+12*u)+d);return y0*np.sinh(t),y0*np.cosh(t)*w
def outr(r,d):
    t,w=gl(np.log(r),0,50+d);x=np.exp(t);wx=x*w;X=np.concatenate([x,1/x]);W=np.concatenate([wx,wx/x**2]);return np.concatenate([X,-X]),np.concatenate([W,W])
p,k,l=kin(.02);v,w=pol(1,.02);th,H=sector(k,v,w);X_=VX('l',p,l)
def seg(y0,keep,D,xs,ws):return (amp(X_,VB(1j*y0,v,w),mom(p,k,y0),keep,y0,th,xs,ws,pre=([(1.,[('Dxi',D)])],0),strip=False)[th[0]]/H[th[0]]/N2).real
def box(y0,keep,D,f,g):
    o=0
    for d in (0,1):
        A,B=f(d),g(1-d);o+=.25*seg(y0,keep,D,[A[0],B[0]],[A[1],B[1]])+.25*seg(y0,keep,D,[B[0],A[0]],[B[1],A[1]])
    return o
def comov(y0,keep,src,m=1.,c=1.,rmax=.5,nr=24,na=16):
    """both thetas outside c sqrt(y0), changer sent to +-i m rho, rho^2=x1^2+x2^2; beyond rmax it may sit anywhere on the X disc"""
    r0=c*y0**.5;t,wt=gl(np.log(r0*2**.5),np.log(rmax),nr);o=0
    for lr,wl in zip(t,wt):
        R=np.exp(lr);a0=np.arcsin(min(1,r0/R));a,wa=gl(a0,pi/2-a0,na)
        X1=np.concatenate([q*R*np.cos(a) for q in (1,1,-1,-1)]);X2=np.concatenate([q*R*np.sin(a) for q in (1,-1,1,-1)])
        o+=seg(y0,keep,[(1,'pt',src),(-.5,'pt',1j*m*R),(-.5,'pt',-1j*m*R)],[X1,X2],np.tile(wa,4)*R*R*wl)
    return o
Y0=(1e-4,1e-5,1e-6)
mix=[2*box(y0,('D+','L+'),[(1,'pt',-1j*y0),(-1,'circ',y0**.75)],lambda d:inn(y0,d),lambda d:outr(y0**.5,d)) for y0 in Y0]
say('4. one theta each side, L- -> neck:',np.round(mix,4),'-> 0 as sqrt(y0)');assert abs(mix[2])<.02 and abs(mix[2]/mix[0])<.15
far=[box(1e-6,('D+','L+'),[(1,'pt',-1e-6j),(-1,'pt',-1j)],lambda d:outr(c*1e-3,d),lambda d:outr(c*1e-3,d)) for c in (1,2,4)]
say('   both thetas with X, L- -> D- straight away, cut |x|>c sqrt(y0), c=1,2,4:',np.round(far,4),'= 16/(pi c)^2');near(far,[16/pi**2/c**2 for c in (1,2,4)],.01)
cm=[comov(y0,('D+','L+'),-1j*y0) for y0 in Y0];cl=[comov(1e-6,('D+','L+'),-1e-6j,c=c) for c in (.1,.03)];c2=comov(1e-6,('D+','L+'),-1e-6j,m=.6)
say('   L- -> comoving with the pair (one changer per disc):',np.round(cm,4),'other changer height',round(c2,4),'lower cuts',np.round(cl,4),'-> 0');assert abs(cm[2])<.01 and abs(c2)<.01
keep_=(v,w,th,H,X_);o=[]
for rep,n in (('0',1),('0',2),('l',2),('l',3)):       # the same two segments for the other cases
    v,w=pol(n,.02);th,H=sector(k,v,w);X_=VX(rep,p,l)
    o.append([2*box(1e-6,('D+','L+'),[(1,'pt',-1e-6j),(-1,'circ',1e-6**.75)],lambda d:inn(1e-6,d),lambda d:outr(1e-3,d)),comov(1e-6,('D+','L+'),-1e-6j)])
say('   same two segments at y0=1e-6 for (A.27) pol 1, 2 and l pol 2, 3:',np.round(o,4).tolist());near(o,0,.02);v,w,th,H,X_=keep_
# a picture choice that does need segments: (D+,D-,L+).  total(y0) = finite part + 1/y0 part
b,L,i,e=two('l',1,('D+','D-','L+'))
def W(y0):return box(y0,('D+','L+'),[(1,'pt',-1j),(-1,'pt',-1j*y0)],lambda d:inn(y0,d),lambda d:inn(y0,d))+2*box(y0,('D+','L+'),[(1,'pt',-1j),(-1,'circ',y0**.75)],lambda d:inn(y0,d),lambda d:outr(y0**.5,d))+far_(y0)
def far_(y0):   # both outside: D- -> comoving pair = (D- -> L-) + (L- -> pair)
    return -box(y0,('D+','L+'),[(1,'pt',-1j*y0),(-1,'pt',-1j)],lambda d:outr(y0**.5,d),lambda d:outr(y0**.5,d))+comov(y0,('D+','L+'),-1j*y0)
yy=np.array([1e-2,4e-3,1e-3,4e-4,1e-4]);M=np.array([yy**-1,yy**-.5,yy**0,yy**.5,yy]).T;c=np.linalg.solve(M,[W(y) for y in yy])
near(c[0]+i,0,.01);near(c[1],0,.1);near(b+c[2],predict('l',1),.05);say('   l      polarisation 1 (D+,D-,L+) bulk %.3f walls %+.3f total %.3f'%(b,c[2],b+c[2]),'; 1/y0 pieces %.3f %+.3f'%(i,c[0]))
# ---- 5. readings and the sixteen-theta integral
say('5. (A.27)/axion scalar for n=0,1,2 thetas: -8, -6, %.3f, %.3f ; step per theta %.3f'%(RES['0',1,('D+','L+','L-')],RES['A',1,('L+','L-')],(RES['0',1,('D+','L+','L-')]+8)/2))
rg=np.random.default_rng(5);Lm=rg.normal(size=(16,16));r=rg.normal(size=(16,16));d0=np.linalg.det(Lm);t=0
for j in range(16):Q=Lm.copy();Q[:,j]=r@Lm[:,j];t+=np.linalg.det(Q)/d0
near(t,np.trace(r),1e-8);h=1e-6;near((1/np.linalg.det(np.linalg.inv(np.eye(16)+h*r))-1)/h,np.trace(r),1e-3);say('   sum over sixteen dilatini of the one-theta remainder = + trace r = first order of det(h)^-1, h=(1+r)^-1')
# pair sum with the numbers above: legs with n_j thetas, sum n_j = 16
for legs in ([1]*16,[2]*8,[2]*3+[1]*10):
    for N in (20,31):
        ns=legs+[0]*(N-len(legs));f=lambda N_:sum(-8+2*n for n in ns)
        assert sum(ns)==16 and f(N)==8*(4-N)          # adding one more tau' leg X to N legs
say('   sum over N legs of (-8+2n) = 8(4-N): thesis (1.96) times 256');print('all checks pass')
