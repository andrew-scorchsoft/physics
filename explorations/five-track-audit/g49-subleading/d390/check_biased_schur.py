#!/usr/bin/env python3
"""D390 BIASED-SCHUR: the disc {W+bar, W+, photon, photon} on D(-1)/D3 in a constant dotted flux, with explicit theta currents.
Units alpha'=1/2 for the chiral fields (field J=i dphi, <JJ>=1/z^2). p = 2 alpha' k1.k2 (open metric). nu = J0 = exact angle/pi.
Every correlator is free-field (bosonised) with cocycles fixed by the covariant lattice. W states sit at 0 and infinity in picture -1.
Runs in about a minute with one thread."""
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ.setdefault(v,"1")
import numpy as np, itertools
from functools import lru_cache
# ---------- covariant lattice (H1..H5; phi), metric (+++++-), cocycles ----------
ETA=np.array([1,1,1,1,1,-1.])
def ip(q,r): return float(np.dot(np.array(q)*ETA,np.array(r)))
def e(i,l=1):
    v=[0.]*6; v[i]=1.; v[5]=l; return v
BAS=np.array([e(0),e(1),e(2),e(3),[0,0,0,0,0,2.],[.5,-.5,.5,.5,.5,-.5]])
GR=np.array([[ip(a,b) for b in BAS] for a in BAS])
CM=np.zeros((6,6))
for i in range(6):
    for j in range(i): CM[i,j]=round(GR[i,j]+GR[i,i]*GR[j,j])%2
BI=np.linalg.inv(BAS)
@lru_cache(None)
def coord(q):
    c=np.array(q)@BI; r=np.round(c); assert np.allclose(c,r),q; return r
@lru_cache(None)
def coc(q,r): return 1.-2.*(int(round(coord(q)@CM@coord(r)))%2)
# ---------- operators: list of (coef,q,tuple of J types), mom=(field,kappa) or None ----------
# J types: ('Z',a),('B',a) a=1,2 along brane (B = conjugate); ('X',i),('Y',i) i=3,4,5 normal (Y conjugate)
GT=[]  # G = psibar J_Z + psi J_B + ...   psi=e^{iH}
for a in range(5):
    m=[0.]*6; m[a]=-1.; m[5]=1.; p=[0.]*6; p[a]=1.; p[5]=1.
    if a<2: GT+= [(tuple(m),('Z',a+1)),(tuple(p),('B',a+1))]
    else:   GT+= [(tuple(m),('X',a+1)),(tuple(p),('Y',a+1))]
class Op:
    def __init__(s,terms,mom=None): s.t=terms; s.mom=mom   # mom: ('B',1,k) means exp(i k Zbar_1)
def attach(op):
    """picture changer times operator, finite part of the local product; asserts no pole"""
    out={}
    for c,q,J in op.t:
        for g,f in GT:
            ex=int(round(ip(g,q))); nq=tuple(np.array(g)+np.array(q)); cc=c*coc(g,q)
            # contraction with momentum: J_Z e^{ikB} ~ k/(z-y)
            pole=0.
            if op.mom and ((f[0]=='Z' and op.mom[0]=='B') or (f[0]=='B' and op.mom[0]=='Z')) and f[1]==op.mom[1]: pole=op.mom[2]
            assert ex>=0,(ex,g,q)
            dbl=[j for j in J if j[1]==f[1] and {j[0],f[0]} in ({'Z','B'},{'X','Y'})]
            assert not(dbl and ex<2)
            if ex==0:
                assert pole==0,"needs Dirac/transversality"
                out[(nq,tuple(sorted(J+(f,))))]=out.get((nq,tuple(sorted(J+(f,)))),0)+cc
            if ex==1 and pole: out[(nq,J)]=out.get((nq,J),0)+cc*pole
            if dbl and ex==2:
                J2=list(J); J2.remove(dbl[0]); out[(nq,tuple(J2))]=out.get((nq,tuple(J2)),0)+cc
    return Op([(c,q,J) for (q,J),c in out.items() if c],op.mom)
half=.5
ABC=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
def current(al,A):   # undotted alpha=0:(+-),1:(-+); picture -1/2
    s=(half,-half) if al==0 else (-half,half)
    return Op([(1.,tuple(np.array(list(s)+[half*x for x in ABC[A]]+[-half])),())])
def gaugino(charge,A,mom):  # dotted spinor ++ or --, conjugate SU(4) weight, picture -1/2
    return Op([(1.,tuple(np.array([half*charge]*2+[-half*x for x in ABC[A]]+[-half])),())],mom)
def nsop(vec,mom):          # picture -1, e^{-phi} e^{i vec.H}
    v=[0.]*6
    i,sg=vec; v[i-1]=float(sg); v[5]=-1.
    return Op([(1.,tuple(v),())],mom)
def raw(q,mom): return Op([(1.,tuple(float(x) for x in q),())],mom)
# ---------- correlator between W states ----------
def g_fun(a,x):
    """sum_{n>=0} x^{n+a}/(n+a), 0<x<1"""
    from scipy.special import hyp2f1
    return x**a/a*hyp2f1(a,1.,a+1.,x)
def correl(ops,pos,ch,nu,v,out=0.):
    """<Wbar| prod ops(pos) |W_ch>, ch=+1 the light state (s=nu-1/2) ; pos are (r,phase angle) arrays; v={3:..}"""
    a=.5+nu
    if isinstance(ch,tuple): vac=[nu,nu]+[half*t for t in ABC[ch[1]]]+[-half]
    else: s=nu-.5 if ch>0 else nu+.5; vac=[s,s,0.,0.,0.,-1.]
    n=len(ops); z=[r*np.exp(1j*f) if f is not None else r**2 for r,f in pos]; lz=[np.log(r)+1j*f if f is not None else 2*np.log(r) for r,f in pos]
    diff={(i,j):z[i]-z[j] for i in range(n) for j in range(i+1,n)}
    # plane waves
    E=1.
    ms=[(i,o.mom) for i,o in enumerate(ops) if o.mom]
    for (i,m),(j,mm) in itertools.combinations(ms,2):
        if m[1]!=mm[1] or m[0]==mm[0]: continue
        iz,ib=(i,j) if m[0]=='Z' else (j,i); k=m[2]*mm[2]
        rz,rb=pos[iz][0],pos[ib][0]
        u=np.minimum(rz,rb)/np.maximum(rz,rb)
        gg=np.where(rz<rb,g_fun(a,u),g_fun(1-a,u)); E=E*np.exp(-k*gg)
    def one(f,i):       # J at z_i : one point + momentum contractions
        r=0.
        if f[0] in 'XY':
            r=v.get(f[1],0.)/z[i]; return r
        for j,m in ms:
            if j==i: 
                assert not (m[1]==f[1] and m[0]!=f[0]); continue
            if m[1]==f[1] and m[0]!=f[0]:
                pw=a-1 if f[0]=='Z' else -a
                r=r+m[2]*np.exp(pw*lz[i]-pw*lz[j])*(z[j]**0)*1./(z[i]-z[j])*1.
        return r
    def two(f,i,h,j):
        if f[1]!=h[1] or f[0]==h[0]: return None
        if f[0] in 'XY': return None if i==j else 1/(z[i]-z[j])**2
        assert i!=j
        if f[0]=='B': f,i,h,j=h,j,f,i
        d=z[j]-z[i]
        return np.exp((a-1)*lz[i])*((a-1)*np.exp(-a*lz[j])/d+np.exp((1-a)*lz[j])/d**2)
    memo1={};memo2={}
    def wick(L):
        if not L: return 1.
        (f,i),R=L[0],L[1:]
        if (f,i) not in memo1: memo1[(f,i)]=one(f,i)
        o=memo1[(f,i)]; tot=0.
        if not np.isscalar(o) or o!=0: tot=o*wick(R)
        for t,(h,j) in enumerate(R):
            key=(f,i,h,j)
            if key not in memo2: memo2[key]=two(f,i,h,j)
            w=memo2[key]
            if w is not None: tot=tot+w*wick(R[:t]+R[t+1:])
        return tot
    tot=0.
    # group by charges
    lists=[o.t for o in ops]
    tgt=(out,out,0.,0.,0.,0.) if np.isscalar(out) else out
    def rec(i,Q,acc):
        if i==n:
            if all(abs(x-y)<1e-9 for x,y in zip(Q,tgt)): yield acc
            return
        for t in lists[i]:
            yield from rec(i+1,tuple(x+y for x,y in zip(Q,t[1])),acc+[t])
    groups={}
    for acc in rec(0,(0.,)*6,[]):
        qs=tuple(t[1] for t in acc); c=1.; J=[]
        for i,t in enumerate(acc): c*=t[0]; J+=[(f,i) for f in t[2]]
        groups.setdefault(qs,[]).append((c,tuple(J)))
    for qs,tl in groups.items():
        sg=1.
        pref=0.
        for i in range(n): pref=pref+ip(qs[i],vac)*lz[i]
        pr=np.exp(pref)
        for i in range(n):
            for j in range(i+1,n):
                sg*=coc(qs[i],qs[j]); ex=int(round(ip(qs[i],qs[j])))
                if ex: pr=pr*diff[(i,j)]**ex
        w=0.
        for c,J in tl: w=w+c*wick(list(J))
        tot=tot+sg*pr*w
    return tot*E, len(groups)

# ================= bottom pair in closed form =================
from scipy.integrate import quad
from scipy.special import digamma
def fp(nu,p):
    """on-shell D_bb - 1/(2nu), continued in p down to 0"""
    a=.5+nu; C=lambda a:-digamma(a)-np.euler_gamma
    def part(a,e0,sub):
        H=lambda y:np.exp(-p*(g_fun(a,1-y)+np.log(y)))*(1-y)**(e0-1) if y>1e-7 else np.exp(-p*C(a))
        near=quad(lambda y:y**p*(H(y)-np.exp(-p*C(a)))/y,0,.5,epsabs=1e-11,limit=300)[0]
        far=quad(lambda T:(np.exp(-p*g_fun(a,np.exp(-T)))/(1-np.exp(-T))-sub)*np.exp(-e0*T),np.log(2),80,epsabs=1e-11,limit=400)[0]
        if sub: far+=(.5**e0-1)/e0
        return near+far,np.exp(-p*C(a))*.5**p
    n1,q1=part(a,2*nu,1.); n2,q2=part(1-a,1-2*nu,0.)
    return n1-n2+((q1-q2)/p if p else C(1-a)-C(a))
def xrule(T1,panels,m):
    X,W=np.polynomial.legendre.leggauss(m); ed=[0.]+[q for q in panels if q<T1]+[T1]; T=[];w=[]
    for a,b in zip(ed[:-1],ed[1:]): T+=list((a+b)/2+(b-a)/2*X); w+=list((b-a)/2*W)
    return np.array(T),np.array(w)
PI=np.pi
# ================= theta contours =================
def spath(x,eta,beta,step=.15,L=18.):
    """path in s=sqrt z that runs along the D(-1) edge (z<0) from infinity to 0 and back: no closing of the contour assumed"""
    m=min(1.,x**.5); M=max(1.,x**.5); hi=np.log(M/m)+L; c=m*eta/np.cos(beta)
    n=int(2*hi/step)+1; t=np.linspace(-hi,hi,n); s=c*np.cosh(t+1j*beta); return s,s*c*np.sinh(t+1j*beta)*(t[1]-t[0])
def oval(x,a,b,step):
    """closed curve round the photons in ln s, half weight"""
    l=abs(np.log(x))/4; A=l+a; n=int((4*A+4*b)/step)//2*2+24; ph=(np.arange(n)+.5)*2*PI/n
    s=np.exp(np.log(x)/4+A*np.cos(ph)+1j*b*np.sin(ph)); return s,.5*2*s*s*(-A*np.sin(ph)+1j*b*np.cos(ph))*2*PI/n
def two(ops,x,ch,nu,v,edge=False,step=.14,swap=False):
    P=[spath(x,*q) for q in ((.25,1.35),(.6,.8))] if edge else [oval(x,*q,step) for q in ((.45,.55),(1.,1.15))]
    if swap: P=P[::-1]
    a,b=np.meshgrid(P[0][0],P[1][0],indexing='ij')
    return (P[0][1][:,None]*P[1][1][None]*correl(ops,[(a,None),(b,None),(1.,0.),(x,0.)],ch,nu,v)[0]).sum()/PI**2
def bottom(p): return [attach(nsop((2,-1),('B',1,p))),attach(nsop((2,1),('Z',1,1.)))]
def gaug(pl,p,A=0):
    o=[current(0,A),current(1,A),gaugino(-1,A,('B',1,p)),gaugino(1,A,('Z',1,1.))]
    return [attach(q) if c=='+' else q for q,c in zip(o,pl)]
def Dk(ops,ch,h,nu,p,tails,norm=1.,T1=30.,m=8,step=.15):
    """pair disc with the strip section; known light exchanges {sg:{gap:coef}} subtracted over the whole strip and integrated exactly"""
    R=isinstance(ch,tuple); dl=h if R else h-ch*nu; v={3:h**.5}; T,w=xrule(T1,[.5,1,2,4,7,11,16,22],m); tot=0
    for sg in (-1,1):
        for Ti,wi in zip(np.append(T,T1),np.append(w,1/(.5-abs(nu)+dl))):      # last entry: tail of the first excited exchange
            x=np.exp(sg*Ti); val=correl(ops,[(1.,0.),(x,0.)],ch,nu,v)[0] if len(ops)==2 else two(ops,x,ch,nu,v,step=step)
            tot+=wi*((val*x).real*np.exp(-dl*Ti)/p*norm-sum(c*np.exp(-g*Ti) for g,c in tails.get(sg,{}).items()))
        tot+=sum(c/g for g,c in tails.get(sg,{}).items())
    return tot
def graded(ops,norm,c,h,nu,p):
    """light part of the pair loop: NS externals W+-, Ramond externals with half weight, exchange products counted once"""
    def add(*a):
        d={}
        for g,cc in a: d[g]=d.get(g,0)+cc
        return d
    a=Dk(ops,1,h,nu,p,{-1:add((h+nu,1.),(h,c))},norm); b=Dk(ops,-1,h,nu,p,{1:add((h-nu,1.),(h,-c))},norm)
    M=[Dk(ops,('R',A),h,nu,p,{-1:{h+nu:c/2},1:{h-nu:-c/2}} if nu else {},norm) for A in (0,1)]
    C=a/(h-nu)+b/(h+nu)-.5*(M[0]+3*M[1])/h-1/(h*h-nu*nu)-c/(h*(h-nu))+c/(h*(h+nu))
    return a,b,M[0],h*C
# ================= eight theta =================
def ops8(raised,k,kp):
    U=[current(0,A) for A in range(4)]; U=[attach(u) if A in raised else u for A,u in enumerate(U)]
    return U+[attach(nsop((2,1),('B',1,k))),attach(nsop((2,1),('Z',1,kp)))]
def four(ops,raised,x,ch,nu,v,N=(10,14,22),fr=(.13,.17,.13,.42),out=0.,single=False,local=False):
    """closed theta contours round both photons (= the edge integral), or only round photon 1 if local"""
    cs=[1.] if single or local else [1.,x]; R={c:(.5 if single else min(c,abs(1-x))) for c in cs}
    order=[A for A in range(4) if A not in raised]+list(raised); tot=0.
    for cc in itertools.product(cs,repeat=4):
        P=[None]*4
        for t,A in enumerate(order):
            n=N[0] if t<2 else N[t-1]; ph=.1+.37*t+np.arange(n)*2*PI/n; d=fr[t]*R[cc[t]]*np.exp(1j*ph); P[A]=(cc[t]+d,1j*d*2*PI/n)
        g=np.meshgrid(*[q[0] for q in P],indexing='ij',sparse=True); w=1.
        for q in np.meshgrid(*[q[1] for q in P],indexing='ij',sparse=True): w=w*q
        tot+=(correl(ops,[(np.abs(q),np.angle(q)) for q in g]+[(1.,0.)]+([] if single else [(x,0.)]),ch,nu,v,out=out)[0]*w).sum()
    return tot/16/PI**4
def D8(raised,nu,p,k=1.5,T1=32.,m=7):
    """on shell, h=nu. Exchange gaps: 2nu (W-, known residue 1), nu (mu, fitted), 1/2-nu (first excited, fitted)"""
    o=ops8(raised,k,p/k); T,w=xrule(T1,[.35,.8,1.5,2.5,4,6,9,13,19,26],m); tot=1/(2*nu); rep=[]
    F=lambda sg,t:-four(o,raised,np.exp(sg*t),1,nu,{3:nu**.5}).real*np.exp(sg*t)/(k*k*p)-(np.exp(-2*nu*t) if sg<0 else 0.)
    for sg,g in ((-1,(nu,.5)),(1,(.5-nu,))):
        Tf=np.linspace(T1-8,T1+4,6); s=np.exp(Tf*min(g)); M=np.exp(-np.outer(Tf,g))*s[:,None]
        c=np.linalg.lstsq(M,np.array([F(sg,t) for t in Tf])*s,rcond=None)[0]; rep.append(float(c[0]))
        tot+=sum(wi*F(sg,t) for t,wi in zip(T,w))+sum(a*np.exp(-q*T1)/q for q,a in zip(g,c))
    return tot,rep
def D8off(ch,h,p,light=(),T1=11.,k=1.5,N=(12,16,24)):
    """eight theta, off shell, nu=0 (slow). Exchange coefficients all fitted; light=(h-1/2,) where the changer mismatch gives a growing channel"""
    o=ops8((0,1),k,p/k); dl=h; T,w=xrule(T1,[.35,.8,1.5,2.5,4,6,9],8); tot=0
    for sg in (-1,1):
        F=lambda t:-four(o,(0,1),np.exp(sg*t),ch,0.,{3:h**.5},N=N).real*np.exp(sg*t-dl*t)/(k*k*p)
        g=np.array((list(light) if sg<0 else [])+[h,h+.5,h+1,h+1.5]); Tf=np.linspace(T1-3.5,T1+4,14); s=np.exp(Tf*min(g))
        M=np.exp(-np.outer(Tf,g))*s[:,None]; sc=abs(M).max(0); c=np.linalg.lstsq(M/sc,np.array([F(t) for t in Tf])*s,rcond=1e-15)[0]/sc
        tot+=sum(wi*F(t) for t,wi in zip(T,w))+sum(a*np.exp(-q*T1)/q for q,a in zip(g,c))
    return tot
def D8mu(A,nu,p,light,gl,gr,T1=16.,k=1.5,N=(10,16,24)):
    """eight theta with an exactly massless mu outside (h=0, flux nu). light={sg:{gap:coef}} known, the rest fitted.
    Not reliable for raised A at nu>=1/4: the gap 1/2-2nu channel is then massless or growing (see BIASED-SCHUR.md, section 3)"""
    o=ops8((0,1),k,p/k); tot=0; T,w=xrule(T1,[.35,.8,1.5,2.5,4,6,9,12.5],8)
    for sg,g in ((-1,gl),(1,gr)):
        kn=light.get(sg,{}); F=lambda t:-four(o,(0,1),np.exp(sg*t),('R',A),nu,{3:0.},N=N).real*np.exp(sg*t)/(k*k*p)-sum(c*np.exp(-q*t) for q,c in kn.items())
        g=np.array(g); Tf=np.linspace(T1-6,T1+1,12); s=np.exp(Tf*min(g)); M=np.exp(-np.outer(Tf,g))*s[:,None]; sc=abs(M).max(0)
        c=np.linalg.lstsq(M/sc,np.array([F(t) for t in Tf])*s,rcond=1e-15)[0]/sc
        tot+=sum(wi*F(t) for t,wi in zip(T,w))+sum(a*np.exp(-q*T1)/q for q,a in zip(g,c))+sum(c_/q for q,c_ in kn.items())
    return tot
if __name__=="__main__":
    import time; t0=time.time(); lap=lambda s:print(s+"  [%.0fs]"%(time.time()-t0),flush=True)
    # 1 calibration of the bottom pair
    V=bottom(2.); a=.7
    for x in (.3,.8):
        gp=x**(a-1)/(1-x); g=g_fun(a,x); d=1e-5; q=lambda y:y**a/(1-y)
        assert abs(-correl(V,[(1.,0.),(x,0.)],1,.2,{})[0]/2-np.exp(-2*g)*(gp**2-(q(x+d)-q(x-d))/(4*d)))<1e-7
    assert abs(g_fun(.5,.09)-np.log(1.3/.7))<1e-13                            # half twist: ln[(1+sqrt x)/(1-sqrt x)]
    for nu in (.05,.2): assert abs(fp(nu,0.)-(PI/np.sin(2*PI*nu)-1/(2*nu)))<1e-8
    for p in (.01,.5,3.): assert abs(fp(1e-5,p)-2*(digamma(.5)-digamma((1+p)/2)))<1e-3
    lap("1 bottom pair: 1/(2h) pole, residue 1, D_bb(p->0)=pi/sin(2 pi h); finite part at h->0 is 2[psi(1/2)-psi((1+p)/2)]")
    # 2 one-photon factors, on and off shell
    for h,nu in ((.1,.1),(.3,.1)):
        v={3:h**.5}
        for al,chg,mom,ch,out in ((0,-1,('B',1,1.),-1,-1.),(1,1,('Z',1,1.),1,1.)):
            r=[]
            for pl in ('-+','+-'):
                o=[current(al,0),gaugino(chg,0,mom)]; o=[attach(q) if c=='+' else q for q,c in zip(o,pl)]
                s,w=spath(1.,.5,1.2,.1); r.append((correl(o,[(s,None),(1.,0.)],ch,nu,v,out=out)[0]*w).sum()/PI)
            assert all(abs(abs(q)-1)<1e-6 for q in r),r
        for rs in ((0,1),(1,3)):
            f=four(ops8(rs,1.5,2.)[:5],rs,1.,-1,nu,v,out=-1.,single=True); assert abs(f-1.5**3)<1e-6
    lap("2 one-photon factors: theta on one gaugino = 1, theta^4 on a top photon = k^3, at h=nu=.1 and at h=.3, nu=.1")
    # 3 two theta on shell: changers on the gaugini, and on the two thetas
    v={3:.3**.5}; o=gaug('++--',3.)
    for x in (.3,1e-3): 
        q=[two(o,x,1,.3,v,True),two(o,x,1,.3,v),two(o,x,1,.3,v,swap=True)]; assert abs(q[0]/q[1]-1)<1e-6 and abs(q[2]/q[1]-1)<1e-6
    for nu in (.2,.1):
        b=fp(nu,3.)+1/(2*nu); q=[Dk(gaug('--++',3.),1,nu,nu,3.,{-1:{2*nu:1.}}),Dk(gaug('++--',3.),1,nu,nu,3.,{-1:{2*nu:1.,nu:2*nu/3}})]
        print("   nu=h=%.1f  bottom %.8f  two theta %.8f (changers on gaugini) %.8f (changers on thetas)"%(nu,b,*q)); assert max(abs(z-b) for z in q)<2e-5
    lap("3 two theta: edge integral = closed contour, both nestings; top = bottom on shell")
    # 4 eight theta on shell
    for nu,p in ((.2,3.),(.1,3.),(.1,2.)):
        d,rep=D8((0,1),nu,p); b=fp(nu,p)+1/(2*nu); print("   nu=h=%.1f p=%g  D_tt %.8f  D_bb %.8f  difference %.1e   mu-gap coefficient %.5f"%(nu,p,d,b,d-b,rep[0])); assert abs(d-b)<2e-5
    lap("4 eight theta: four explicit (two raised), four pulled at photon 2: D_tt = D_bb")
    # 5 class test off shell, nu = r h
    p=3.; lim=2*(digamma(.5)-digamma((1+p)/2))
    for r in (0.,.5):
        q=[]
        for h in (.1,.05):
            B=graded(bottom(p),-1,0.,h,r*h,p); A=graded(gaug('++--',p),1,2*r*h/p,h,r*h,p); q.append((A[3]-B[3],(B[3]-1/(h*(1-r*r)))*(1-r*r)/2))
            print("   r=%.1f h=%.2f  W+ external: top-bottom %+.5f, mu external %+.5f ; h*DeltaC(graded) %+.7f ; bottom finite part %.5f (limit %.5f)"%(r,h,A[0]-B[0],A[2]-B[2],q[-1][0],q[-1][1],lim))
        assert abs(q[1][0])<(1e-5 if r==0 else .3*abs(q[0][0])+1e-5)
    lap("5 the off-shell shift is the same for W and mu and cancels in the graded loop")
    for r,p in ((0.,3.),(.5,3.),(0.,2.)):
        q=[Dk(gaug('++--',p),1,h,r*h,p,{-1:({h+r*h:1.,h:2*r*h/p} if r else {h:1.})})-Dk(bottom(p),1,h,r*h,p,{-1:{h+r*h:1.}},-1) for h in (.02,.01,.005)]
        a,b=2*q[1]-q[0],2*q[2]-q[1]; L=(4*b-a)/3; print("   p=%g r=%.1f  W shift, h->0: %.5f   -(2/p)(1-r) = %.5f"%(p,r,L,-2*(1-r)/p)); assert abs(L+2*(1-r)/p)<2e-4
    lap("6 that shift tends to -(2/p)(1-J0/h): zero at the biased point, no p^0 partner")
    # 7 theta contours kept round their own photon: integrands equal, off shell too
    worst=0; k=1.5
    for p in (3.,1.1):
        for h,nu in ((.1,.1),(.1,0.),(.02,.01)):
            for ch in (1,-1,('R',0),('R',2)):
                for x in (.01,.3,3.):
                    v={3:h**.5}; t=four(ops8((0,1),k,p/k),(0,1),x,ch,nu,v,N=(12,16,26),local=True)/k**2
                    b=correl([attach(nsop((2,-1),('B',1,k))),attach(nsop((2,1),('Z',1,p/k)))],[(1.,0.),(x,0.)],ch,nu,v)[0]; worst=max(worst,abs(t-b)/abs(b))
    assert worst<1e-5; lap("7 eight theta, contours beside their own photon: top = bottom at every x for W+, W-, mu, on and off shell; worst %.1e"%worst)
    import sys
    if '--full' in sys.argv:
        m0=D8mu(0,.15,2.,{-1:{.15:.075},1:{-.15:-.075}},[.35,.5,.65,1.],[.2,.35,.5,.65,.85]); m2=D8mu(2,.25,2.,{-1:{-.25:.125}},[.25,.5,.75,1.,1.25],[.25,.5,.75,1.,1.25])
        lap("8 eight theta with a massless mu outside, h=0: mu_0 (nu=.15) %.1e, mu_2 (nu=.25) %.1e; the bottom pair gives 0"%(m0,m2)); assert abs(m0)<1e-4 and abs(m2)<1e-4
        h=.05; W=D8off(1,h,3.); assert abs(W-Dk(gaug('++--',3.),1,h,0.,3.,{-1:{h:1.}}))<1e-4; lap("9 off shell, J0=0, p=3, h=.05: W external %.5f, same as two theta"%W)
        for p in (2.,3.):
            h=.01; print("   off shell, J0=0, h=.01, p=%g: mu_0 %.4f (-2/p=%.4f)  mu_2 %.4f (-2/p-2=%.4f)"%(p,D8off(('R',0),h,p,(),10.),-2/p,D8off(('R',2),h,p,(h-.5,),10.),-2/p-2),flush=True)
    print("ALL PASS")
