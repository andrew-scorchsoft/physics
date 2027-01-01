#!/usr/bin/env python3
"""Blind check of the theta entry (see BLIND-THETA.md).

Engine A: Wick theorem for bc, eta-xi, phi, X and Clifford words for two spin fields; explicit picture
          changers averaged on the rotation-symmetric circle of each closed puncture; explicit b-ghost.
Engine B: independent; psi, S, phi bosonised on the odd (5,1) lattice with cocycles (four spin fields).
alpha'=1 as in chapter 1 of the thesis, doubled chiral correlators on the upper half plane, x = theta position.
Real phases: both one-point functions equal, A_dtau' = 2/pi (thesis: 2i/pi), so A_2' = -A_2(thesis), S' = S/i.
"""
import time; T0=time.time()
# ---------------- engine A
import numpy as np, itertools
# ---- gamma matrices (Euclidean, 32x32)
def gammas():
    s1=np.array([[0,1],[1,0]],complex);s2=np.array([[0,-1j],[1j,0]]);s3=np.diag([1,-1]).astype(complex);I=np.eye(2)
    g=[]
    def kr(l):
        m=np.array([[1.+0j]])
        for a in l:m=np.kron(m,a)
        return m
    for a in range(5):
        g.append(kr([s3]*a+[s1]+[I]*(4-a)));g.append(kr([s3]*a+[s2]+[I]*(4-a)))
    return np.array(g),kr([s3]*5)
G,G11=gammas()
SP=np.where(np.diag(G11).real>0)[0]; SM=np.where(np.diag(G11).real<0)[0]
def sl(v): return np.tensordot(v,G,axes=(0,0))
class Kin:
    def __init__(s,seed=1,spk=None,scale=1.):
        r=np.random.default_rng(seed)
        def null():
            a=r.normal(size=10)+1j*r.normal(size=10)
            a[9]=np.sqrt(-np.sum(a[:9]**2)+0j);return a
        s.p=null();s.k=null()
        if spk is not None:
            # rescale k so that p.k = spk
            s.k*=spk/np.dot(s.p,s.k)
        def dual(q):
            a=null();return a/np.dot(a,q)
        s.lp=dual(s.p);s.lk=dual(s.k)
        lam=r.normal(size=32)+1j*r.normal(size=32)
        lam=sl(s.k)@lam   # k-slash lam = 0
        s.lam=(lam-G11@lam)/2  # chirality -, so that one psi gives chirality +
        s.pk=np.dot(s.p,s.k)
# ---- graded words
# elementary field: (type, pos, data)  types: c b eta dxi phi psi R
ORD={'b':0,'c':1,'eta':2,'deta':2,'dxi':2,'phi':3,'psi':4,'R':5}
def odd(f): return (f[2]%2==1) if f[0]=='phi' else True
def canon(word):
    """sign and lists in canonical order"""
    sign=1; w=list(word)
    n=len(w)
    for i in range(1,n):
        j=i
        while j>0 and ORD[w[j-1][0]]>ORD[w[j][0]]:
            if odd(w[j-1]) and odd(w[j]): sign=-sign
            w[j-1],w[j]=w[j],w[j-1]; j-=1
    return sign,w
def bc(bs,cs):
    if len(cs)-len(bs)!=3: return 0.
    r=1.
    for i in range(len(bs)):
        for j in range(i+1,len(bs)): r=r*(bs[i]-bs[j])
    for i in range(len(cs)):
        for j in range(i+1,len(cs)): r=r*(cs[i]-cs[j])
    for b in bs:
        for c in cs: r=r/(b-c)
    return r
def etaxi(fs):
    """Wick with zero mode of xi removed; eta(a)dxi(b)=1/(a-b)^2"""
    if not fs: return 1.
    if len(fs)%2: return 0.
    f=fs[0]; tot=0.
    for j in range(1,len(fs)):
        g=fs[j]
        if (g[0]=='dxi')==(f[0]=='dxi'): continue
        s=(-1)**(j-1)
        a,b=(f,g) if g[0]=='dxi' else (g,f)
        d=1/(a[1]-b[1])**2 if a[0]=='eta' else -2/(a[1]-b[1])**3
        if f[0]=='dxi': d=-d
        r=etaxi(fs[1:j]+fs[j+1:])
        tot=tot+s*d*r
    return tot
def correlator(word,V,U):
    """word: list of fields incl. 0 or 2 R fields ('R',pos,(q,label)).  V: dict name->vector. U: dict label->spinor (only on second R).
    Result: if R present: array (...,32) (open index on the first = theta), else scalar array."""
    s,w=canon(word)
    bs=[f[1] for f in w if f[0]=='b'];cs=[f[1] for f in w if f[0]=='c']
    if len(cs)-len(bs)!=3: return 0.
    ex=[f for f in w if f[0] in('eta','deta','dxi')]
    e=etaxi(ex)
    if np.isscalar(e) and e==0: return 0.
    ph=[f for f in w if f[0]=='phi'];ps=[f for f in w if f[0]=='psi'];R=[f for f in w if f[0]=='R']
    qt=sum(f[2] for f in ph)+sum(f[2][0] for f in R)
    if abs(qt+2)>1e-9: return 0.
    r=s*bc(bs,cs)*e
    for i in range(len(ph)):
        for j in range(i+1,len(ph)):
            r=r*(ph[i][1]-ph[j][1])**(-ph[i][2]*ph[j][2])
    if not R:
        def pf(l):
            if not l:return 1.
            if len(l)%2:return 0.
            t=0.
            for j in range(1,len(l)):
                d=V2(V,l[0][2],l[j][2])
                if d==0: continue
                t=t+(-1)**(j-1)*d/(l[0][1]-l[j][1])*pf(l[1:j]+l[j+1:])
            return t
        return r*pf(ps)
    R1,R2=R
    if R1[2][1]!='th':
        R1,R2=R2,R1; r=-r
    x,(q1,_)=R1[1],R1[2]; w_,(q2,lab)=R2[1],R2[2]
    # local exponents
    ex1={};pos={}
    for f in ph:
        k=id(f[1]) if not np.isscalar(f[1]) else f[1]
        pos[k]=f[1]; a=ex1.setdefault(k,[0,0]); a[0]+=-f[2]*q1; a[1]+=-f[2]*q2
    for f in ps:
        k=id(f[1]) if not np.isscalar(f[1]) else f[1]
        pos[k]=f[1]; a=ex1.setdefault(k,[0,0]); a[0]-=.5;a[1]-=.5
    for k,(a,b) in ex1.items():
        assert abs(a-round(a))<1e-9 and abs(b-round(b))<1e-9,(a,b)
        r=r*(pos[k]-x)**int(round(a))*(pos[k]-w_)**int(round(b))
    exx=-q1*q2-1.25
    out=0.
    def rec(l,un,co):
        nonlocal out
        if not l:
            k=len(un); e_=exx+k/2
            if abs(e_-round(e_))>1e-9: raise ValueError('chirality')
            vec=U2(V,U,tuple(un),lab)   # Gamma(v_k)...Gamma(v_1) U ; row order: A index leftmost
            cf=np.asarray(co*(x-w_)**int(round(e_))*2**(-k/2))
            if vec.ndim==2: out=out+cf*np.trace(vec)
            else: out=out+cf[...,None]*vec
            return
        f=l[0]
        for j in range(1,len(l)):
            g=l[j]; d=V2(V,f[2],g[2])
            if d==0: continue
            rec(l[1:j]+l[j+1:],un,co*(-1)**(j-1)*d*(f[1]-w_)*(g[1]-x)/(f[1]-g[1]))
        rec(l[1:],un+[f[2]],co*(-1)**0)
    # unpaired first element stays first: pairing signs computed as elements are removed in order
    rec(ps,[],r)
    return out
_c={}
def reset(): _c.clear()
def V2(V,a,b):
    k=(a,b)
    if k not in _c:
        d=np.dot(V[a],V[b]); _c[k]=0 if abs(d)<1e-14 else d
    return _c[k]
def U2(V,U,un,lab):
    k=(un,lab)
    if k not in _c:
        v=U[lab]
        # matrix order Gamma(v_k)...Gamma(v_1): v_k leftmost
        for a in un: v=sl(V[a])@v if (a,'m') not in _c else _c[(a,'m')]@v
        _c[k]=v
    return _c[k]
S2=np.sqrt(2)
BAS=['e%d'%a for a in range(10)]
def setup(kin):
    reset()
    V={'p':kin.p,'k':kin.k,'lp':kin.lp,'lk':kin.lk}
    for a in range(10):
        v=np.zeros(10,complex);v[a]=1;V[BAS[a]]=v
    U={}
    for a in range(10): U['g%d'%a]=G[a]@kin.lam
    U['K']=sl(kin.lk)@kin.lam       # lk-slash lam
    U['lam']=kin.lam
    for a in V: _c[(a,'m')]=sl(V[a])
    return V,U
def pco(p,exps):
    """exps: list of (pos, name, sign). returns list of terms; ('T2') psi contracted with sum 1/2 q/(p-z)"""
    o=[(1,[('c',p,0),('dxi',p,0)],None)]
    from collections import defaultdict
    d=defaultdict(float)
    for z,n,s in exps: d[n]=d[n]+s*.5/(p-z)
    for n in d: o.append((S2*d[n],[('phi',p,1),('psi',p,n)],None))
    o.append((1,[('b',p,0),('phi',p,2),('deta',p,0)],None))
    return o
def F3(p): return [('b',p,0),('phi',p,2),('eta',p,0)]
def kingen(seed,s):
    """order-one vectors with p.k = s"""
    from scipy.optimize import fsolve
    k=Kin(seed); r=np.random.default_rng(seed+100)
    while True:
        v=k.k.copy()
        for it in range(200):
            # Newton for (v.v, v.p)=(0,s) with min-norm update
            J=np.array([2*v,k.p]); F=np.array([v@v,v@k.p-s])
            dv=np.linalg.lstsq(J,-F,rcond=None)[0]; v=v+dv
            if abs(dv).max()<1e-15:break
        k.k=v
        def dual(q):
            while True:
                a=r.normal(size=10)+1j*r.normal(size=10); a[9]=np.sqrt(-np.sum(a[:9]**2)+0j)
                if abs(a@q)>1.5: return a/(a@q)
        k.lp=dual(k.p);k.lk=dual(k.k)
        lam=r.normal(size=32)+1j*r.normal(size=32); lam=sl(k.k)@lam
        k.lam=(lam-G11@lam)/2; k.pk=k.p@k.k
        return k
# ---------- reduced vertices: transverse frames + 6 common orthogonal directions
def ortho(M):
    """complex-orthogonal basis (bilinear form) of the column span of M"""
    out=[]
    for v in M:
        for it in range(2):
            for o in out: v=v-(o@v)*o
        out.append(v/np.sqrt(v@v+0j))
    return out
def setup2(kin):
    V,U=setup(kin)
    def transverse(q,l,others):
        pr=lambda v: v-(v@l)*q-(v@q)*l
        return ortho([pr(o) for o in others])
    tp=transverse(kin.p,kin.lp,[kin.k,kin.lk]); tk=transverse(kin.k,kin.lk,[kin.p,kin.lp])
    for i in (0,1): V['tp%d'%i]=tp[i];V['tk%d'%i]=tk[i]
    sp=ortho([kin.p,kin.p+kin.lp,kin.k+.3*kin.lp,kin.lk]) if abs(kin.p@kin.p)>1e-3 else ortho([kin.p+kin.lp,kin.p-.7*kin.lp,kin.k+.3*kin.lp,kin.lk])
    r=np.random.default_rng(5); ns=[]
    while len(ns)<6:
        v=r.normal(size=10)+0j
        for it in range(2):
            for o in sp+ns: v=v-(o@v)*o
        ns.append(v/np.sqrt(v@v+0j))
    for i in range(6): V['n%d'%i]=ns[i]
    for i in range(4): V['s%d'%i]=sp[i]
    for a in V: _c[(a,'m')]=sl(V[a])
    for a in ['tk0','tk1']+['n%d'%i for i in range(6)]: U['g'+a]=sl(V[a])@kin.lam
    U['ksl']=sl(kin.k)
    return V,U
FULL=['s%d'%i for i in range(4)]+['n%d'%i for i in range(6)]
def dil2(z,zb,w,ver):
    """w='p' or 'k'. terms flagged 'N' for orthogonal sum. ver 'i' or (g1,g2)"""
    q={'p':('tp','p','lp'),'k':('tk','k','lk')}[w]
    def t(c,a,b): return (-c/np.sqrt(8),[('c',z,0),('c',zb,0),('phi',z,-1),('psi',z,a),('phi',zb,-1),('psi',zb,b)])
    o=[t(1,q[0]+'0',q[0]+'0')+(0,),t(1,q[0]+'1',q[0]+'1')+(0,),t(1,'N','N')+(1,)]
    if ver!='i':
        g1,g2=ver
        o+=[t(1,q[1],q[2])+(0,),t(1,q[2],q[1])+(0,),
              (g1/np.sqrt(8),[('c',z,0),('c',zb,0),('phi',z,-2),('dxi',z,0),('eta',zb,0)],0),
              (g2/np.sqrt(8),[('c',z,0),('c',zb,0),('phi',zb,-2),('dxi',zb,0),('eta',z,0)],0)]
    return o
def dino2(z,zb,c1,c2,ver='i'):
    """c1 NSR + c2 RNS, ver 'i' : sum over 8 transverse gamma^i lam ; ver ('lk',x): adds x * k^nu lk-slash lam;
    ver ('gh',g,h): gamma^nu lam + ghost completion g*(..)"""
    o=[]
    for c,(zn,zr) in ((c1,(z,zb)),(c2,(zb,z))):
        if c==0: continue
        def t(co,v,u,fl=0):
            ns=[('phi',zn,-1),('psi',zn,v)];r=[('R',zr,(-.5,u))]
            return (co*c,[('c',z,0),('c',zb,0)]+(ns+r if zn is z else r+ns),fl)
        o+=[t(1,'tk0','gtk0'),t(1,'tk1','gtk1'),t(1,'N','gN',1)]
        if ver!='i':
            o+=[t(1,'k','K')]
            g=ver[1]
            # ghost piece: e^{-2phi}dxi (zn) * eta e^{phi/2} S_mu(zr)
            gh=[('phi',zn,-2),('dxi',zn,0)]; rr=[('eta',zr,0),('R',zr,(.5,'lam'))]
            o+=[(g*c,[('c',z,0),('c',zb,0)]+(gh+rr if zn is z else rr+gh),0)]
    return o
def sub(word,n):
    s=[]
    for f in word:
        if f[0]=='psi' and f[2]=='N': s.append((f[0],f[1],n))
        elif f[0]=='R' and f[2][1]=='gN': s.append((f[0],f[1],(f[2][0],'g'+n)))
        else: s.append(f)
    return s
SQ=S2
def circ(c,r,N):
    t=np.exp(2j*np.pi*(np.arange(N)+.5)/N); return c+r*t,r*t/N   # points, dp/(2 pi i)
class Leg:
    """closed puncture with optional averaged PCO. terms from vertex list. side None/'z'/'zb'"""
    def __init__(s,terms,z,zb,mom): s.t=terms;s.z=z;s.zb=zb;s.mom=mom
def Bact(word,y):
    """B=(1/y) oint z b acting from the left on the word: derivation"""
    o=[];sg=1
    for i,f in enumerate(word):
        if f[0]=='c': o.append((sg*f[1]/y,word[:i]+word[i+1:]))
        if odd(f): sg=-sg
    return o
def grid(*arrs):
    """independent quadratures -> broadcastable flattened arrays (pts, weight)"""
    P=np.meshgrid(*[a[0] for a in arrs],indexing='ij');W=np.meshgrid(*[a[1] for a in arrs],indexing='ij')
    return [p.ravel() for p in P],[w.ravel() for w in W]
def total(pre,legs,V,U,quads,pcos,y=None,N=12,r=.05,post=None):
    """correlator < pre  X..leg1  (B) X..leg2 > integrated.
    pre: function(list of quad points)-> [(coef,word)];  quads: list of (pts,weights) for pre;
    pcos: list (leg index, side) ; if y not None, B acts on leg 2 (index 1) including its PCO."""
    qs=list(quads); cen=[]
    for (li,sd) in pcos:
        L=legs[li]; c=L.z if sd=='z' else L.zb
        qs.append(circ(c,r*abs(L.z.imag),N)); cen.append((li,sd))
    pts,ws=grid(*qs) if qs else ([],[])
    nq=len(quads); wt=1.
    for a in ws[:nq]: wt=wt*a
    exps=[]
    for L in legs: exps+=[(L.z,L.mom,1),(L.zb,L.mom,-1)]
    # X correlator of exponentials
    ex=1.
    L1,L2=(legs+[None,None])[:2]
    pcoterms=[]
    for a,(li,sd) in enumerate(cen):
        L=legs[li];p=pts[nq+a];w=ws[nq+a]
        z,zb=(L.z,L.zb) if sd=='z' else (L.zb,L.z)
        K=(z-zb)/((p-z)*(p-zb)); dK=-K*(1/(p-z)+1/(p-zb))
        tt=[(c*K*w,wd,None) for c,wd,_ in pco(p,exps)]
        tt.append((-dK*w,F3(p),None))
        pcoterms.append((li,p,K*w,tt))
    import itertools
    tot=0.
    combos=[[]] 
    for (li,p,Kw,tt) in pcoterms: combos=[c+[(li,t)] for c in combos for t in tt]
    extra=[]
    if len(pcoterms)==2:
        (la,pa,Ka,_),(lb,pb,Kb,_)=pcoterms
        # double contraction of i dX i dX = +1/2 eta/(pa-pb)^2, times 2
        cc=Ka*Kb*SQ*SQ*.5/(pa-pb)**2
        for e in FULL: extra.append([(la,(cc,[('phi',pa,1),('psi',pa,e)],None)),(lb,(1.,[('phi',pb,1),('psi',pb,e)],None))])
    for cmb in combos+extra:
        for cp,wp in pre(pts[:nq]):
            co=cp*wt; w1=[];w2=[]
            for li,(c,wd,_) in cmb:
                co=co*c
                if li==0:w1=w1+wd
                else:w2=w2+wd
            for c1,v1,f1 in legs[0].t:
                if len(legs)==1:
                    if f1: c1=c1*6; v1=sub(v1,'n0')
                    tot=tot+summ(co*c1,correlator(wp+w1+v1,V,U)); continue
                if f1: c1=c1*6; v1=sub(v1,'n0')
                for c2_,v2_,f2 in legs[1].t:
                    alt=[(c2_,v2_)] if not f2 else ([(c2_,sub(v2_,'n0')),(5*c2_,sub(v2_,'n1'))] if f1 else [(6*c2_,sub(v2_,'n0'))])
                    for c2,v2 in alt:
                        W2=w2+v2
                        for cb,wb in (Bact(W2,y) if y is not None else [(1.,W2)]):
                            r_=correlator(wp+w1+v1+wb,V,U)
                            if np.isscalar(r_) and r_==0: continue
                            tot=tot+summ(co*c1*c2*cb,r_)
    return tot
def summ(c,r):
    r=np.asarray(r);c=np.asarray(c)
    if r.ndim and r.shape[-1]==32:
        q=c[...,None]*r
        return q.reshape(-1,32).sum(0) if q.ndim>1 else q
    q=c*r
    return q.sum()
from scipy.integrate import quad
from scipy.special import digamma
class Fit:
    def __init__(s,pw,even=False):
        s.pw=list(pw)
        s.names=['u^%d'%n for n in pw]+['1/(1-u)','1/(1-u)^2','1/(1+u)','1/(1+u)^2']
        if even=='odd': s.names=['u^%d'%n for n in pw]+['A1','A2']
        s.odd=even=='odd'
    def b(s,y):
        u=(1-y)/(1+y);J=2/(1+u)**2
        f=[u**n for n in s.pw]
        t=[1/(1-u),1/(1-u)**2,1/(1+u),1/(1+u)**2]
        f+=[t[0]-t[2],t[1]-t[3]] if s.odd else t
        return np.array(f,float)/J
    def fit(s,ys,v):
        A=np.array([s.b(y) for y in ys]);v=np.asarray(v)
        sc=np.abs(v).reshape(len(ys),-1).max(1)+1e-30
        A2=A/sc[:,None];n=np.linalg.norm(A2,axis=0)
        c=np.linalg.lstsq(A2/n,(v.T/sc).T,rcond=None)[0]
        c=(c.T/n).T
        return c,np.abs(((A@c-v).T/sc)).max()
    def integ(s,c,q):
        """(finite,log(1/eps),1/eps) parts of int_eps^1 dy u^q R"""
        c=np.asarray(c);n=len(s.pw);fin=0
        for i,m in enumerate(s.pw): fin=fin+c[i]/(q+m+1)
        L=-np.log(2)-np.euler_gamma
        r=[0]*4
        r[0]=(L-digamma(1+q),1,0); r[1]=(.5-q-q*L+q*digamma(q),-q,.5)
        for j,k in ((2,1),(3,2)):
            r[j]=(quad(lambda u:np.real((u+0j)**q)/(1+u)**k,0,1)[0]+1j*quad(lambda u:np.imag((u+0j)**q)/(1+u)**k,0,1)[0],0,0)
        if s.odd: r=[tuple(np.subtract(r[0],r[2])),tuple(np.subtract(r[1],r[3]))]
        log=inv=0
        for i,t in enumerate(r): fin=fin+c[n+i]*t[0];log=log+c[n+i]*t[1];inv=inv+c[n+i]*t[2]
        return fin,log,inv

def QV(kin,V,U,cc,vl,N=16,r=.3):
    z,zb=1j,-1j; ex=[(z,'k',1),(zb,'k',-1)]; tot=np.zeros(32,complex)
    probe=[('c',3.1,0),('dxi',-2.3,0),('R',0.2,(-.5,'th')),('phi',1.7,-1),('psi',1.7,'lp')]
    for cen in(z,zb):
        p,w=circ(cen,r,N)
        for cv,wv,fl in dino2(z,zb,*cc,vl):
            for cv_,wv_ in ([(cv,wv)] if not fl else [(cv,sub(wv,'n%d'%i)) for i in range(6)]):
                for cg,wg,_ in pco(p,ex):
                    if wg[0][0]!='phi': continue
                    tot=tot+summ(cv_*cg*w,correlator(probe+[('eta',p,0)]+wg+wv_,V,U))
    return tot

# ---------------- engine B
LAT=r"""
import numpy as np, itertools
met=np.diag([1.]*5+[-1.])
B=np.array([[1,-1,0,0,0,0],[0,1,-1,0,0,0],[0,0,1,-1,0,0],[0,0,0,1,-1,0],[0,0,0,1,1,0],[.5]*5+[-.5]])
Gr=np.rint(B@met@B.T).astype(int); Bi=np.linalg.inv(B)
Mc=np.array([[ (Gr[i,j]+Gr[i,i]*Gr[j,j])%2 if i>j else 0 for j in range(6)] for i in range(6)])
def co(a):
    c=np.asarray(a)@Bi; r=np.rint(c); assert np.allclose(c,r); return r.astype(int)
def eps(ca,cb): return 1-2*((np.einsum('...i,ij,...j->...',ca,Mc,cb))%2)
def dot(a,b): return np.rint(np.einsum('...i,i,...i->...',a,np.diag(met),b)).astype(int)
Sw=np.array([s for s in itertools.product((.5,-.5),repeat=5) if np.prod(s)>0])   # 16 weights, chirality of b0
S_=np.hstack([Sw,np.full((16,1),-.5)])
Vw=np.vstack([np.eye(5),-np.eye(5)])      # +a (0..4), -a (5..9)
V_=np.hstack([Vw,np.full((10,1),-1.)]);VP=np.hstack([Vw,np.full((10,1),1.)])
cj=np.array([5,6,7,8,9,0,1,2,3,4])
cV=np.ones(10); 
for i in range(5,10): cV[i]=eps(co(V_[i]),co(V_[cj[i]]))   # <V_i V_-i> = +1
two=np.array([0,0,0,0,0,2.])
cP=cV*eps(co(two)[None],co(V_))                            # e^{phi}psi defined by e^{2phi} acting on e^{-phi}psi
ms=np.array([eps(co(VP[i]),co(V_[cj[i]]))*cP[i]*cV[cj[i]] for i in range(10)]); assert len(set(ms))==1; SG=ms[0]
# three-point couplings g^i_{ab} = <S_a S_b V_i>, order S_a S_b V_i
def trip(a,b,c): return eps(co(a),co(b))*eps(co(a),co(c))*eps(co(b),co(c))
g=np.zeros((10,16,16))
for i in range(10):
    for a in range(16):
        for b in range(16):
            if np.allclose((S_[a]+S_[b]+V_[i])[:5],0): g[i,a,b]=trip(S_[a],S_[b],V_[i])*cV[i]
def comp(v):   # real vector -> coefficients so that v.psi = sum_i coef_i psi^i, psi^{+-a}=(psi1 +- i psi2)/sqrt2
    a=v[0::2];b=v[1::2]; return np.concatenate([(a-1j*b),(a+1j*b)])/np.sqrt(2)
def gs(v): return np.tensordot(comp(v),g,(0,0))
e=np.eye(10)
gt=np.array([np.linalg.inv(gs(e[m])) for m in range(10)])   # upper-index gamma-tilde for unit vectors
N0=None
def gts(v): return np.tensordot(v,gt,(0,0))
r=np.random.default_rng(0);a_,b_=r.normal(size=10),r.normal(size=10)
assert np.allclose(gs(a_)@gts(b_)+gs(b_)@gts(a_),2*(a_@b_)*np.eye(16)); assert np.allclose(gs(a_),gs(a_).T)
def circ(c,r,N):
    t=np.exp(2j*np.pi*(np.arange(N)+.5)/N);return c+r*t,r*t/N
def gh(y):
    z=[1j,-1j,1j*y,-1j*y];v=lambda a,b,c:(a-b)*(a-c)*(b-c)
    return 1j*v(z[0],z[1],z[3])+1j*v(z[0],z[1],z[2])
def corr4S2V(kin,y,which,side):
    ''' <S_th(x) S_a(i) S_b(-i) [psi e^-phi](zn) S_d(zr)  [X: sqrt2 e^phi psi.Q](p averaged on side) >; returns lower-index 16-vector'''
    p_,k=kin.p,kin.k
    zn,zr,sg=(1j*y,-1j*y,1) if which=='NSR' else (-1j*y,1j*y,-1)
    c1,c2=circ(1j,.15*(1-y),10),circ(1j*y,.15*min(y,1-y)*1.6,10)
    xs=np.concatenate([c1[0],c2[0]]);wx=2j*np.pi*np.concatenate([c1[1],c2[1]])
    cen=zn if side=='NS' else zr
    ps,wp=circ(cen,.03*min(y,1-y),6)
    K=(cen-np.conj(cen))/((ps-cen)*(ps-np.conj(cen)))*wp
    chi=kin.chi; lam=gs(k)@chi                    # lower index, gt(k) lam = 0
    f=gts(p_)
    Pm=np.eye(10)-np.outer(k,kin.lk)-np.outer(kin.lk,k)
    # U^{nu d}: coefficient of psi^i S_d : sum_nu comp(P e_nu)_i  (gt_nu lam)_d
    Ui=np.array([comp(Pm[:,n]) for n in range(10)]).T@np.array([gt[n]@lam for n in range(10)])   # (i,d)
    Qp=comp(p_);Qk=comp(k)
    qp=.5*(1/(ps-1j)-1/(ps+1j)); qk=.5*sg*(1/(ps-zn)-1/(ps-zr))
    out=np.zeros(16,complex)
    # enumerate nonzero component choices
    ab=np.argwhere(abs(f)>1e-13); idd=np.argwhere(abs(Ui)>1e-13)
    I=np.array([(a,b,i,d,j) for a,b in ab for i,d in idd for j in range(10)])
    tot=Sw[I[:,0]]+Sw[I[:,1]]+Vw[I[:,2]]+Sw[I[:,3]]+Vw[I[:,4]]
    ok=np.all(np.isclose(abs(tot),.5),axis=1); I=I[ok];tot=tot[ok]
    th=-tot; key={tuple(s):n for n,s in enumerate(Sw)}
    tn=np.array([key.get(tuple(t),-1) for t in th]); I=I[tn>=0];tn=tn[tn>=0]
    ops=[S_[tn],S_[I[:,0]],S_[I[:,1]],V_[I[:,2]],S_[I[:,3]],VP[I[:,4]]]
    cc=[co(o) for o in ops]; sgn=np.ones(len(I))
    X,Pp=np.meshgrid(xs,ps,indexing='ij');X=X.ravel();Pp=Pp.ravel()
    pos=[X,1j,-1j,zn,zr,Pp]
    W=(wx[:,None]*K[None,:]).ravel(); 
    wpq=np.tile(qp,len(xs)),np.tile(qk,len(xs))
    E=[];D=[]
    for i in range(6):
        for j in range(i+1,6):
            sgn=sgn*eps(cc[i],cc[j]); E.append(dot(ops[i],ops[j])); D.append((pos[i]-pos[j])*np.ones_like(X))
    E=np.array(E).T
    amp=sgn*f[I[:,0],I[:,1]]*Ui[I[:,2],I[:,3]]*cV[I[:,2]]*cP[I[:,4]]
    un,inv=np.unique(E,axis=0,return_inverse=True);inv=inv.ravel()
    val=np.ones((len(un),len(X)),complex)
    for m in range(15):
        for v in np.unique(un[:,m]): val[un[:,m]==v]*=D[m]**int(v)
    A=val@(W*wpq[0]);Bq=val@(W*wpq[1])
    np.add.at(out,tn,np.sqrt(2)*amp*(Qp[I[:,4]]*A[inv]+Qk[I[:,4]]*Bq[inv]))
    return gh(y)*out*SG,lam
def proj(kin,v,lam):
    S=np.array([lam,gs(kin.lp)@gts(kin.p)@lam,gs(kin.p)@gts(kin.lk)@lam,gs(kin.lp)@gts(kin.lk)@lam]).T
    c=np.linalg.lstsq(S,v,rcond=None)[0];return c,np.linalg.norm(S@c-v)/np.linalg.norm(v)
"""
lat={}
exec(LAT,lat)

# ---------------- amplitudes
I2=(1,1); GH=('gh',S2); ZB={'NSR':'z','RNS':'zb'}; SD={'z':'zb','zb':'z'}
FO=Fit([-1,1],'odd'); F2=Fit([-5,-3,-1,1,3],'odd'); Y2=np.linspace(.1,.6,9); YS=np.array([.14,.25,.38,.52]); s0=1e-3
pre=lambda q:[(1.,[('R',q[0],(-.5,'th'))])]
def structs(kin):
    l=kin.lam; return np.array([l, sl(kin.lp)@sl(kin.p)@l, sl(kin.p)@sl(kin.lk)@l, sl(kin.lp)@sl(kin.lk)@l]).T
def project(S,v):
    c=np.linalg.lstsq(S,v,rcond=None)[0]; assert np.linalg.norm(S@c-v)<1e-7*np.linalg.norm(v); return c
def finite(vals,q,F=None,ys=None):
    F=F or FO; c,e=F.fit(YS if ys is None else ys,np.array(vals)); assert e<1e-6,e
    f,l,inv=F.integ(c,q); return f,l/q,inv
def side(which,mode): return ZB[which] if mode=='NS' else SD[ZB[which]]
def DD(seed,v1,v2,s1,s2):
    kin=kingen(seed,s0);V,U=setup2(kin)
    f,l,inv=finite([total(lambda q:[(1.,[])],[Leg(dil2(1j,-1j,'p',v1),1j,-1j,'p'),Leg(dil2(1j*y,-1j*y,'k',v2),1j*y,-1j*y,'k')],V,U,[],[(0,s1),(1,s2)],y=y) for y in Y2],kin.pk,F2,Y2)
    assert abs(l+4)<.02 and abs(inv)<1e-5
    return f,kin.lp@kin.k,kin.lk@kin.p
def D3(seed,v1,vl,s1,mode,which):
    """vertex region / N_theta (N_theta=-4 pi i), half of the dilatino"""
    kin=kingen(seed,s0);V,U=setup2(kin);S=structs(kin);cc=(-1,0) if which=='NSR' else (0,1);vals=[]
    for y in YS:
        a=circ(1j,.03,6);b=circ(1j*y,.045*y,6)
        xq=(np.concatenate([a[0],b[0]]),2j*np.pi*np.concatenate([a[1],b[1]]))
        vals.append(project(S,total(pre,[Leg(dil2(1j,-1j,'p',v1),1j,-1j,'p'),Leg(dino2(1j*y,-1j*y,*cc,vl),1j*y,-1j*y,'k')],V,U,[xq],[(0,s1),(1,side(which,mode))],y=y,N=8)))
    f,l,inv=finite(vals,kin.pk); assert abs(l[0]/NT+4)<.02 and abs(inv).max()<1e-4
    return f/NT,kin.lp@kin.k,kin.lk@kin.p
NT=-4j*np.pi
def kapD(ver,s1):
    kin=kingen(1,s0);V,U=setup2(kin);h=1e-3
    return total(lambda q:[(1/h,[('c',-h/2,0),('c',h/2,0),('phi',0.,-2),('dxi',0.,0)])],[Leg(dil2(1j,-1j,'p',ver),1j,-1j,'p')],V,U,[],[(0,s1)])
def kapTheta(vl,mode,which):
    """principal value of int dx <S(x) kappa^1(0) V_lambda(i)>"""
    kin=kingen(1,s0);V,U=setup2(kin);h=1e-3;cc=(-1,0) if which=='NSR' else (0,1)
    pr=lambda q:[(1/h,[('R',q[0],(-.5,'th')),('c',-h/2,0),('c',h/2,0),('phi',0.,-2),('dxi',0.,0)])]
    L=[Leg(dino2(1j,-1j,*cc,vl),1j,-1j,'k')]
    def I(c,sg): q=circ(c,.2,20); return total(pr,L,V,U,[(q[0],2j*np.pi*sg*q[1])],[(0,side(which,mode))])
    return project(structs(kin),(I(1j,1)+I(-1j,-1))/2)[0]

# 1. BRST closure
kin=kingen(2,.3);V,U=setup2(kin)
def dil_probe(ver,p):
    op=[('c',0.,0),('phi',0.,-1),('psi',0.,'lk')];ex=[(1j,'p',1),(-1j,'p',-1)];h=1e-5;t=0
    for cv,wv,fl in dil2(1j,-1j,'p',ver):
        for cv_,wv_ in ([(cv,wv)] if not fl else [(cv,sub(wv,'n%d'%i)) for i in range(6)]):
            for cp,wp,_ in pco(p,ex): t+=cv_*cp*correlator(op+wp+wv_,V,U)
            t+=cv_*(correlator(op+F3(p+h)+wv_,V,U)-correlator(op+F3(p-h)+wv_,V,U))/(2*h)
    return t
PS=(.3+.2j,1.7-.4j,-2.2+.9j)
for ver in ('i',I2): assert np.ptp(np.array([dil_probe(ver,p) for p in PS]).real)<1e-7 and abs(dil_probe(ver,PS[0])+2*kin.p@kin.lk)<1e-7
base=np.array([dil_probe((0,0),p) for p in PS]);d1=np.array([dil_probe((1,0),p) for p in PS])-base;d2=np.array([dil_probe((0,1),p) for p in PS])-base
g12=np.linalg.solve(np.array([[d1[i]-d1[0],d2[i]-d2[0]] for i in (1,2)]),-np.array([base[i]-base[0] for i in (1,2)]))
assert np.allclose(g12,1,atol=1e-6); print('dilaton (A.27): closed only for ghost coefficients',np.round(g12.real,6),'; same <phi> as (A.28) once divided by sqrt8')
for cc in ((1,0),(0,1)):
    assert np.linalg.norm(QV(kin,V,U,cc,'i'))<1e-8
    a=QV(kin,V,U,cc,('gh',0.));b=QV(kin,V,U,cc,('gh',1.))-a; g=-np.vdot(b,a)/np.vdot(b,b)
    assert np.linalg.norm(a)>1 and abs(g-S2)<1e-8 and np.linalg.norm(a+g*b)<1e-8
print('dilatino: printed vertex (A.34) NOT closed; transverse version and ghost completion (coefficient sqrt2) closed')

# 2. kappa^1 couplings; exchange = (1/2)<V1 kappa><...>
for ver in ('i',I2):
    assert abs(kapD(ver,'z')+np.sqrt(8))<1e-5 and abs(kapD(ver,'zb')-np.sqrt(8))<1e-5
kT={(vl,m,w):kapTheta({'i':'i','gh':GH}[vl],m,w)/NT for vl in('i','gh') for m in ('NS','R') for w in('NSR','RNS')}
SG={'z':-1,'zb':1}
ex3=lambda s1,vl,m,w: .5*SG[s1]*np.sqrt(8)*kT[vl,m,w]
# 3. two dilatons
for v1,v2,ca,cb in (('i','i',-2,-2),(I2,I2,0,0),('i',I2,-2,0)):
    for s1 in ('z','zb'):
        f,a,b=DD(1,v1,v2,s1,'z'); ex=.5*8*SG[s1]*SG['z']
        assert abs(f+ex-(-4+ca*a+cb*b))<.01,(v1,v2,s1,f)
        print('<D D>',v1,v2,'side',s1,'vertex const %.3f'%(f-ca*a-cb*b).real,'+ kappa %+.1f'%ex,'=> -4, l_p.k: %d, l_k.p: %d'%(ca,cb))
# axion: normalised by <phi^mu A> = <phi^mu D>; then <D A> and <A A>
PC=(np.eye(32)-G11)/2
def ax(z,zb): return [(1.,[('c',z,0),('c',zb,0),('R',z,(-.5,'th')),('R',zb,(-.5,'ax'))],0)]
kin=kingen(1,s0);V,U=setup2(kin);U['ax']=sl(kin.k)@PC
NA=-2/correlator([('c',0.,0),('phi',0.,-1),('psi',0.,'lk')]+ax(1j,-1j)[0][1],V,U)
for ver in ('i',I2):
    U['ax']=NA*sl(kin.k)@PC
    for a_ in [k for k in _c if k[1]=='ax' and k[0]!='ax']: del _c[a_]
    f,l,inv=finite([total(lambda q:[(1.,[])],[Leg(dil2(1j,-1j,'p',ver),1j,-1j,'p'),Leg(ax(1j*y,-1j*y),1j*y,-1j*y,'k')],V,U,[],[(0,'z')],y=y) for y in Y2],kin.pk,F2,Y2)
    a=kin.lp@kin.k; assert abs(f+4+(2*a if ver=='i' else 0))<.01 and abs(l+4)<.02
    print('<D A>',ver,'=> -4, l_p.k:',-2 if ver=='i' else 0)
def AA(y):
    F=sl(kin.p)@PC;H=sl(kin.k)@PC;Z=[1j,-1j,1j*y,-1j*y];d=lambda i,j:Z[i]-Z[j]
    t12=sum(np.trace(g@F)*np.trace(g@H) for g in G);cr=sum(np.trace(g@F@g@H) for g in G)
    return NA**2*lat['gh'](y)*(-.5*t12/(d(0,1)*d(1,2)*d(1,3)*d(2,3))+.5*cr/(d(0,2)*d(2,1)*d(2,3)*d(1,3))-.5*cr/(d(0,3)*d(3,1)*d(3,2)*d(1,2)))
f,l,inv=finite([AA(y) for y in YS],kin.pk); assert abs(f+4)<.01 and abs(l+4)<.02; print('<A A> => -4')
# 4. dilaton-dilatino-theta, engine A
runs=[('i','i','z','NS','NSR'),('i','i','zb','NS','NSR'),('i','i','z','R','NSR'),('i','i','z','NS','RNS'),('i','gh','z','NS','NSR'),(I2,'i','z','NS','NSR'),(I2,'i','zb','NS','NSR')]
for n_,(v1,vl,s1,m,w) in enumerate(runs):
    f,a,b=D3(1+n_%2,v1,{'i':'i','gh':GH}[vl],s1,m,w); e=ex3(s1,vl,m,w); t=f.copy();t[0]+=e
    want=np.array([-3-(2*a if v1=='i' else 0), .5 if v1=='i' else 0, -.5 if vl=='i' else 0, 0])
    assert np.abs(t-want).max()<.01,(v1,vl,s1,m,w,t,want)
    print('<D lam th>/N',v1,vl,s1,m,w,'vertex const %.3f'%(f[0]+(2*a if v1=='i' else 0)).real,'+ kappa %+.3f'%e.real,'=> -3; lp p:',np.round(t[1].real,3),' p lk:',np.round(t[2].real,3),'  [%.0fs]'%(time.time()-T0),flush=True)
# 5. axion-dilatino-theta, engine B, both picture assignments
for w in ('NSR','RNS'):
    for m in ('NS','R'):
        kin=kingen(3,s0);kin.chi=np.random.default_rng(3).normal(size=16)+0j;vals=[]
        for y in YS:
            v,lam=lat['corr4S2V'](kin,y,w,m);c,e=lat['proj'](kin,v,lam);assert e<1e-7;vals.append(c)
        f,l,inv=finite(vals,kin.pk);n=l[0]/-4; t=f/n
        assert np.abs(t-np.array([-3,0,-.5,0])).max()<.01
        print('<A lam th>/N',w,m,np.round(t.real,3))
# 6. assemble.  A_2 rows: D(p) with dtau'(k): -4-4 ; A(p): -4-4 (A A = -4, D A = -4 - 2 l.k)
tr={'D i':16*(8-6)+16*1,'D ii':16*(8-6),'A':16*(8-6)}   # tr(l-slash p-slash)=16 l.p
S={k:np.pi/2*v for k,v in tr.items()}
print('16 dV per field / pi:',{k:v/np.pi for k,v in S.items()},' dtau: (i)',(S['D i']+S['A'])/2/np.pi,'(ii)',(S['D ii']+S['A'])/2/np.pi)
assert np.isclose((S['D i']+S['A'])/2,20*np.pi) and np.isclose((S['D ii']+S['A'])/2,16*np.pi)
print('ok %.0fs'%(time.time()-T0))
