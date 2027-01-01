#!/usr/bin/env python3
"""D390 FULL-NECK: theta-dressed photon pairs on the D(-1)/D3 disc with the COMPLETE picture changer (SWY A.28), and the vertical segments.

Charges (H1..H5; phi; sigma[c=+1]; chi[xi=+1]) in the large Hilbert space, xi(y) leftmost.  The matter part (lattice cocycles, DN propagators,
vertices) is taken from check_theta_dress.py; the ghosts, the primitives and every test below are new here.
zeta = sqrt z; D(-1) edge zeta imaginary, D3 edge zeta>0.  Legs at 0 and infinity and photon 2 carry c; photon 1 is integrated.
Omega(p(v)) = <X(p)..V1> - p' <d xi(p)..cV1> is the closed form; L is the 0-form with X(p)-X(q) replaced by xi(p)-xi(q): Omega_A-Omega_B = -dL/dz.
Default run about a minute.  The eight-theta neck terms are in long_full_neck.py."""
import itertools, os, time
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(_v, '1')
import numpy as np
np.seterr(all='ignore')
AL = 2.0                                            # alpha'

# ------------------------------------------------------------------ lattice operators: charges (H1..H5; phi)
g = np.array([1, 1, 1, 1, 1, -1.])
dot = lambda a, b: float(np.sum(g*a*b))


def find_cocycle():
    L = []
    for i, sg in itertools.product(range(5), (1, -1)):
        for ph in (1, -1):
            e = np.zeros(6); e[i] = sg; e[5] = ph; L.append((e, 0))
    for s in itertools.product((.5, -.5), repeat=5):
        if np.prod(np.sign(s)) > 0:
            L.append((np.array(list(s)+[-.5]), 1))
    Q = np.array([q for q, _ in L]); st = np.array([s for _, s in L]); D = (Q*g)@Q.T
    low = [(i, j) for i in range(6) for j in range(i)]
    for signs in itertools.product((1, -1), repeat=15):
        M = np.zeros((6, 6))
        for (i, j), s in zip(low, signs):
            M[i, j] = s
        A = Q@M@Q.T
        if np.allclose(np.exp(1j*np.pi*(A-A.T+D-np.outer(st, st))), 1):
            return M


M = find_cocycle(); assert M is not None
eps = lambda q, p: np.exp(1j*np.pi*(q@M@p))
PX = -0.5*1j*np.sqrt(2/AL)                          # changer: -1/2 exp(phi) G, SWY (A.26), (A.28)
PSI = [(i, sg) for i in range(5) for sg in (1, -1)]


def unit(i, sg, p):
    e = np.zeros(6); e[i] = sg; e[5] = p; return e


def vec(i, sg):                                     # psi.V = sum psi^{sg i} (vec(i,sg).V)
    v = np.zeros(10, complex); v[2*i] = 1/np.sqrt(2); v[2*i+1] = -sg*1j/np.sqrt(2); return v


comp = lambda V, i, sg: np.dot(vec(i, sg), V)
kd = lambda i, sg: np.conj(vec(i, sg))              # polarisation with V.psi = psi^{sg i}


def raise_R(terms, k=None):                         # changer onto a picture -1/2 vertex
    out = []
    for c, q, ins in terms:
        for i, sg in PSI:
            p = unit(i, sg, 1); d = dot(p, q)
            if abs(d) < 1e-9:
                out.append((c*PX*eps(p, q), p+q, ins+[vec(i, sg)]))
                assert k is None or abs(comp(k, i, sg)) < 1e-12       # on shell
            elif k is not None and abs(d-1) < 1e-9 and abs(comp(k, i, sg)) > 0:
                out.append((c*PX*eps(p, q)*(-1j*AL)*comp(k, i, sg), p+q, ins))
    return out


def raise_w(q, far=False):                          # changer onto w (at 0) or wbar (at infinity)
    out = []
    for i, sg in PSI:
        p = unit(i, sg, 1); d = dot(p, q)
        if (i < 2 and abs(d-.5) < 1e-9) or i >= 2:
            out.append((PX, p, [vec(i, sg)]) if far else (PX*eps(p, q), p+q, [vec(i, sg)]))
    return out


boson = lambda pol: [(comp(pol, i, sg), unit(i, sg, -1), []) for i, sg in PSI if abs(comp(pol, i, sg)) > 1e-12]


def boson0(pol, k):                                 # picture 0: pol.dX + (k.psi)(pol.psi)
    out = [(PX*eps(unit(0, 1, 1), unit(0, -1, -1)), np.zeros(6), [np.asarray(pol, complex)])]
    for (i, sg), (j, s2) in itertools.product(PSI, PSI):
        c = comp(k, i, sg)*comp(pol, j, s2)
        if abs(c) < 1e-12 or (i, sg) == (j, s2):
            continue
        assert i != j
        p, q = unit(i, sg, 1), unit(j, s2, -1)
        out.append((PX*(-1j*AL)*c*eps(p, q), p+q, []))
    return out


# ------------------------------------------------------------------ matter Wick contractions; z None = at w, 'inf' = at wbar
def one(v, z, mom, chi):
    far = isinstance(z, str); r = 0
    c6 = np.dot(v[4:], chi)
    if abs(c6) > 1e-14:                             # classical dX^a = -i sqrt(alpha') chi^a / z
        r = r-1j*np.sqrt(AL)*c6*(1 if z is None or far else 1/z**2)
    for k, zl in mom:
        kk = np.dot(v, k)
        if abs(kk) > 1e-14:
            r = r+1j*kk*(AL/zl if z is None else -AL*zl if far else -AL*zl/(z*(z**2-zl**2)))
    return r


def two(v, z, v2, z2):
    a, b = np.dot(v[:4], v2[:4]), np.dot(v[4:], v2[4:]); sp_ = lambda x: x is None or isinstance(x, str)
    if sp_(z):
        z, z2 = z2, z
    if sp_(z):
        return -(AL/4)*a
    if z2 is None:
        return -(AL/4)*a/z**3
    if isinstance(z2, str):
        return -(AL/4)*a/z
    r = 0
    if abs(a) > 1e-14:
        r = r-(AL/4)*a*(z/z2+z2/z)/(z**2-z2**2)**2
    if abs(b) > 1e-14:
        r = r-(AL/2)*b/(z**2-z2**2)**2
    return r


def wick(ins, mom, chi):
    if not ins:
        return 1.
    (v, z), rest = ins[0], ins[1:]; r = 0; o = one(v, z, mom, chi)
    if not (np.isscalar(o) and o == 0):
        r = o*wick(rest, mom, chi)
    for m in range(len(rest)):
        t = two(v, z, *rest[m])
        if not (np.isscalar(t) and t == 0):
            r = r+t*wick(rest[:m]+rest[m+1:], mom, chi)
    return r


# ------------------------------------------------------------------ vertices
S6 = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
sp6 = lambda A, sg: [.5*sg*s for s in S6[A]]
Rv = lambda a, b, A, sg: [(1., np.array([.5*a, .5*b]+sp6(A, sg)+[-.5]), [])]
theta = lambda A, al=1: Rv(al, al, A, 1)            # undotted current
lam = lambda A, al: Rv(al, -al, A, -1)              # dotted current
wop = lambda al: np.array([.5*al, -.5*al, 0, 0, 0, -1.])
mu = lambda A: np.array([0, 0]+sp6(A, 1)+[-.5])
one_ = np.array(1.+0j)


def scal(A, B):
    q = -(np.array(S6[A])+np.array(S6[B]))/2.; i = int(np.argmax(np.abs(q))); return kd(2+i, int(q[i]))


KT, KB = 1.3, 0.9
k1, k2 = kd(0, -1)*KT, kd(0, 1)*KB                  # k1 = lambda1 lt1, lambda1=(--), lt1=(-+); k2 with lambda2=(++), lt2=(+-)
bot1, bot2, top1, top2 = kd(1, 1), kd(1, -1), kd(1, -1), kd(1, 1)
assert abs(np.dot(k1, k1))+abs(np.dot(k1, top1))+abs(np.dot(k1, bot1))+abs(np.dot(k2, top2)) < 1e-12

def circles(spec):
    """theta contours closed on the photons.  spec: per theta a list of (centre, radius, nodes)."""
    nd = []
    for m, L in enumerate(spec):
        zz, ww = [], []
        for c, r, n in L:
            ph = np.exp(2j*np.pi*(np.arange(n)+.5+.13*m)/n); zz.append(c+r*ph); ww.append(1j*r*ph*2*np.pi/n*(c+r*ph))
        nd.append((np.concatenate(zz), np.concatenate(ww)))
    G = np.meshgrid(*[x[0] for x in nd], indexing='ij', sparse=True); W = 1.
    for m, (_, w) in enumerate(nd):
        sh = [1]*len(nd); sh[m] = -1; W = W*w.reshape(sh)
    return G, W

# ================= ghost-complete correlator
G8=np.array([1,1,1,1,1,-1.,1,1]); d8=lambda a,b: float(np.sum(G8*a*b))
M8=np.zeros((8,8)); M8[:6,:6]=M; M8[6,5]=2; M8[7,5]=2; M8[7,6]=1
ep=lambda q,p: np.exp(1j*np.pi*(q@M8@p))
E8=np.eye(8); C_,Xi_,Ph_=E8[6],E8[7],E8[5]
def mul(a,b):            # product of exponentials with regular OPE, coefficient
    return ep(a,b),a+b
# op term: (coef, q, ins, dvec or None, self)  dvec: derivative weight vector
def lift(terms):         # 6-charge term -> 8
    return [(c,np.concatenate([q,[0,0]]),ins,None) for c,q,ins in terms]
def cmul(terms):         # c(z) times operator
    return [(c*ep(C_,q),q+C_,ins,d) for c,q,ins,d in terms]
def emul(c0,q0,terms):
    return [(c0*c*ep(q0,q),q+q0,ins,d) for c,q,ins,d in terms]
def Xop(ghost=True,matter=True):
    out=[]
    if matter:
        out+= [(PX,np.concatenate([unit(i,sg,1),[0,0]]),[vec(i,sg)],None) for i,sg in PSI]
    if ghost:
        out.append((ep(C_,Xi_),C_+Xi_,[],Xi_))                               # c d xi
        c1,q1=mul(-Xi_,2*Ph_); c2,q2=mul(q1,-C_)                             # eta e^{2phi} b
        out.append((-.25*c1*c2,q2,[],2*(-Xi_)+2*Ph_-C_))
    return out
xi=[(1.,Xi_,[],None)]; dxi=[(1.,Xi_,[],Xi_)]
BG=np.array([0,0,0,0,0,-2.,3,1])
def pow_(z,n): return z**n
def corrG(ops,q0,qinf,chi=np.zeros(6),y=7.3+0j,near=None,far=None,far_c=1):
    """ops: (terms,zeta,k or None), ordered from the infinity leg to the 0 leg.  Legs c e^{-phi}V or c e^{-phi/2}V (6-charges).
    near: None|'X'|'xi' fused on the leg at 0; far: same at infinity.  xi(y) stands leftmost."""
    q0=np.concatenate([q0,[1,0]]); qi=np.concatenate([qinf,[far_c,0]]); need=BG-qi
    nl=near if isinstance(near,list) else [(1.,q0,[],None)] if near is None else [(ep(Xi_,q0),q0+Xi_,[],None)] if near=='xi' else near_X(q0)
    fl=[(1.,np.zeros(8),[],None)] if far is None else [(-1.,Xi_,[],None)] if far=='xi' else far_X(qi)
    ops=[(xi,np.array(np.sqrt(y)),None),(fl,None,None)]+list(ops); n=len(ops)
    zs=[o[1] for o in ops]; mom=[(k,z) for _,z,k in ops if k is not None]; res=0
    lists=[o[0] for o in ops]+[nl]
    lo=[np.min([t[1] for t in L],axis=0) for L in lists]; hi=[np.max([t[1] for t in L],axis=0) for L in lists]
    LO=[sum(lo[m:],np.zeros(8)) for m in range(n+2)]; HI=[sum(hi[m:],np.zeros(8)) for m in range(n+2)]
    def rec(m,acc,cb):
        if m==n+1:
            if np.max(np.abs(acc-need))<1e-9: yield cb
            return
        if np.any(acc+LO[m]>need+1e-9) or np.any(acc+HI[m]<need-1e-9): return
        for t in lists[m]: yield from rec(m+1,acc+t[1],cb+[t])
    idx=[m for m in range(n) if m!=1]
    ld={(m,l):zs[m]**2-zs[l]**2 for m in idx for l in idx if m<l}
    for cb in rec(0,np.zeros(8),[]):
        qn=cb[-1]; qs=[t[1] for t in cb[:-1]]; f=qn[0]
        for t in cb[:-1]: f=f*t[0]
        acc=qn[1].copy()
        for m in range(n-1,-1,-1):
            f=f*ep(qs[m],acc); acc=acc+qs[m]
        for m in idx:
            e=int(round(2*d8(qs[m],qn[1])))
            if e: f=f*zs[m]**e
            for l in idx:
                if l>m:
                    r=int(round(d8(qs[m],qs[l])))
                    if r: f=f*ld[m,l]**r
        D=[(m,cb[m][3]) for m in idx if cb[m][3] is not None]
        if D:
            S=[]
            for m,dv in D:
                s=d8(dv,qn[1])/zs[m]**2
                for l in idx:
                    if l!=m:
                        a=d8(dv,qs[l])
                        if a: s=s+a/(zs[m]**2-zs[l]**2)
                S.append(s)
            def W(ix):
                if not ix: return 1.
                i,r=ix[0],ix[1:]; t=S[i]*W(r)
                for j in r:
                    g=d8(D[i][1],D[j][1])
                    if g: t=t+g/(zs[D[i][0]]**2-zs[D[j][0]]**2)**2*W([x for x in r if x!=j])
                return t
            f=f*W(list(range(len(D))))
        ins=[(v,zs[m]) for m in idx for v in cb[m][2]]+[(v,None) for v in qn[2]]+[(v,'inf') for v in cb[1][2]]
        w_=wick(ins,mom,chi)
        if np.isscalar(w_) and w_==0: continue
        res=res+f*w_
    for (ka,za),(kb_,zb) in itertools.combinations(mom,2):
        kk=np.dot(ka,kb_)
        if abs(kk)>1e-14: res=res*(((za-zb)/(za+zb))**2)**(AL*kk)
    return res
def ghostpart():
    c1,q1=mul(-Xi_,2*Ph_); c2,q2=mul(q1,-C_); return -.25*c1*c2,q2,2*(-Xi_)+2*Ph_-C_
def near_X(q0):
    out=[]
    for i,sg in PSI:
        p=unit(i,sg,1); d=dot(p,q0[:6]); p8=np.concatenate([p,[0,0]])
        if (i<2 and abs(d-.5)<1e-9) or i>=2: out.append((PX*ep(p8,q0),p8+q0,[vec(i,sg)],None))
    c,q2,dv=ghostpart(); assert abs(d8(q2,q0)-1)<1e-9
    return out+[(c*ep(q2,q0)*d8(dv,q0),q0+q2,[],None)]
def far_X(qi):
    out=[]
    for i,sg in PSI:
        p=unit(i,sg,1); d=dot(p,qi[:6])
        if (i<2 and abs(d-.5)<1e-9) or i>=2: out.append((PX,np.concatenate([p,[0,0]]),[vec(i,sg)],None))
    c,q2,dv=ghostpart(); tot=BG-qi-q2; assert abs(d8(q2,tot)-1)<1e-9,d8(q2,tot)
    return out+[(-c*d8(dv,tot),q2,[],None)]
def fix(terms6m1, terms60):   # fixed picture-0 vertex: c V0 - 1/4 eta e^{phi} V ; given V(-1) and V0=PCO-fused 6-terms
    a=cmul(lift(terms60)); c1,q1=mul(-Xi_,2*Ph_); c2,q2=mul(q1,-C_)
    b=[]
    for c,q,ins,d in cmul(lift(terms6m1)):      # eta e^{2phi} b fused on c e^{-phi}V : D*(z-w)^1 -> d.q = (2phi-b part).(c e^-phi)
        dv=2*(-Xi_)+2*Ph_-C_
        assert abs(d8(q2,q)-1)<1e-9
        b.append((-.25*c1*c2*c*ep(q2,q)*d8(dv,q),q+q2,ins,None))
    return a+b

# ================= fused vertices
Xf=Xop()
DV=2*(-Xi_)+2*Ph_-C_
c1_,q1_=mul(-Xi_,2*Ph_); c2_,q2_=mul(q1_,-C_)
def ghost_fuse(terms):     # eta e^{2phi} b part of X fused on an operator it has a simple zero with (after b-c pole)
    out=[]
    for c,q,ins,d in terms:
        e=d8(q2_,q); assert abs(e-1)<1e-9,(e,q)
        out.append((-.25*c1_*c2_*c*ep(q2_,q)*d8(DV,q),q+q2_,ins,None))
    return out
def raised(t6):            # integrated, riding changer, c d xi cancelled by the descent term
    return lift(raise_R(t6))+ghost_fuse(lift(t6))
fuse_xi=lambda terms: emul(1.,Xi_,terms)

# ================= attached placement and the chain to the local one
pol1={0:bot1,2:scal(0,1),4:top1}; pol2={0:bot2,2:scal(0,1),4:top2}
Z=lambda x:np.array(x+0j)
def legs(p,q,s):
    kt=k1*(s/(AL*KT*KB)); return kt,(pol1[p],kt),(pol2[q],k2)
FV=lambda e,k:fix(boson(e),boson0(e,k))
def setup(p,q,s,rais):
    kt,a,b=legs(p,q,s); th=[theta(m,1) for m in range(p)]+[theta(m,-1) for m in range(q)]
    return kt,a,b,th
def grids(p,q,v,wh,nod,rp=.002,rm=.03):
    d=abs(1-v); sp=[]
    for m,x in enumerate(wh):
        r=(rp[m] if isinstance(rp,(list,tuple)) else rp*(1+.3*m) if m<p else rm*(1+.3*(m-p))); c=(v,1.)[x]; sp.append([(c,r*min(c,d),nod[m])])
    return circles(sp)
def dressed(p,q,s,rais,wX,iX,v,nr=5,nu=3,ghost=True,pro=None,**kw):
    """integrand in dz, attached changers, ghosts kept"""
    kt,a,b,th=setup(p,q,s,rais); tot={}
    for wh in itertools.product((0,1),repeat=p+q):
        Gd,W=grids(p,q,v,wh,(nr if isinstance(nr,(list,tuple)) else [nr if m in rais else nu for m in range(p+q)]),**kw)
        ops=[(FV(*b),Z(1.),k2),(lift(boson0(*a)),Z(v),kt)]+[((raised(t) if ghost else lift(raise_R(t))) if m in rais else lift(t),Gd[m],None) for m,t in enumerate(th)]
        tot[wh]=np.sum(corrG(ops,wop(1),wop(-1),near='X' if wX else None,far='X' if iX else None)*W)
    return tot
def Ldist(p,q,s,rais,wX,iX,v,nr=5,nu=3,pro=(.3,-.34,.26),only=None,**kw):
    """0-form for the vertical chain attached -> home groups.  returns dict distribution -> array of step values"""
    kt,a,b,th=setup(p,q,s,rais); d=abs(1-v); u1=min(1,d/v); u2=min(1,d); out={}; N=len(rais)+wX+iX; cap=(p+q)//2
    def plan(wh):
        nin=sum(1 for x in wh if x==0); nout=p+q-nin
        # rule: extra changers beside a photon = half its thetas; odd split: the overloaded side is rounded down
        n1=nin//2 if (nin%2==0 or nin>p) else N-nout//2
        side={('w',):0 if v<1 else 1,('inf',):1 if v<1 else 0}
        src=[(('th',j),wh[j]) for j in rais]+([(('w',),side[('w',)])] if wX else [])+([(('inf',),side[('inf',)])] if iX else [])
        cnt=[n1,N-n1]; used=[0,0]; st=[]; left=[]
        for x,sd in src:
            if used[sd]<cnt[sd]: st.append((x,sd)); used[sd]+=1
            else: left.append(x)
        for x in left:
            sd=0 if used[0]<cnt[0] else 1; st.append((x,sd)); used[sd]+=1
        k=[0,0]; r=[]
        for x,sd in st:
            r.append((x,(v*(1+pro[k[0]]*u1)) if sd==0 else 1+pro[k[1]]*u2)); k[sd]+=1
        return r
    V2f=(FV(*b),Z(1.),k2); V1f=(FV(*a),Z(v),kt)
    for wh in (itertools.product((0,1),repeat=p+q) if only is None else only):
        Gd,W=grids(p,q,v,wh,(nr if isinstance(nr,(list,tuple)) else [nr if m in rais else nu for m in range(p+q)]),**kw); res=[]; steps=plan(wh)
        for i,(src,pp) in enumerate(steps):
            done=[x for x in steps[:i]]; rest=[x[0] for x in steps[i+1:]]; base=[(Xf,Z(x[1]),None) for x in done]
            near='X' if ('w',) in rest else None; far='X' if ('inf',) in rest else None
            T=lambda x=None:[((raised(t) if ('th',m) in rest else fuse_xi(lift(t)) if m==x else lift(t)),Gd[m],None) for m,t in enumerate(th)]
            g=lambda ops,**k:corrG(ops,wop(1),wop(-1),**k)
            B_=g([(xi,Z(pp),None)]+base+[V2f,V1f]+T(),near=near,far=far)
            if src[0]=='th': A_=(-1)**src[1]*g(base+[V2f,V1f]+T(src[1]),near=near,far=far)
            elif src[0]=='w': A_=g(base+[V2f,V1f]+T(),near='xi',far=far)
            else: A_=g(base+[V2f,V1f]+T(),near=near,far='xi')
            res.append(np.sum((A_-B_)*W))
        out[wh]=np.array(res)
    return out
def bareZ(s):
    kt=k1*(s/(AL*KT*KB)); v=1e-9
    return corrG([(FV(bot2,k2),Z(1.),k2),(lift(boson0(bot1,kt)),Z(v),kt)],wop(1),wop(-1))*v*v

# ================= local placement
def omB(p,q,s,cnt,v,pro=(.3,-.34,.26),nu=3,wr=None,**kw):
    """home section: cnt=(n1,n2) extra changers beside each photon, thetas bare; full 1-form dz incl. moving-changer descent. per distribution"""
    kt,a,b,th=setup(p,q,s,()); d=abs(1-v); u1=min(1,d/v); u2=min(1,d); sg=1 if v>1 else -1
    u1p=0 if d/v>1 else None; P=[]
    for i in range(cnt[0]):
        r=pro[i]; x=v*(1+r*u1); dx=(1+r) if d/v>=1 else 1+r*sg; P.append((x,x*dx/v))
    for i in range(cnt[1]):
        r=pro[i]; x=1+r*u2; dx=0 if d>=1 else r*sg; P.append((x,x*dx/v))
    V2f=(FV(*b),Z(1.),k2); V1f=(FV(*a),Z(v),kt); V1i=(lift(boson0(*a)),Z(v),kt); out={}
    for wh in (itertools.product((0,1),repeat=p+q) if wr is None else wr):
        Gd,W=grids(p,q,v,wh,[nu]*(p+q),**kw); T=[(lift(t),Gd[m],None) for m,t in enumerate(th)]
        g=lambda ops:np.sum(corrG(ops,wop(1),wop(-1))*W)
        r=g([(Xf,Z(x),None) for x,_ in P]+[V2f,V1i]+T)
        for i,(x,dx) in enumerate(P):
            if dx: r=r-dx*g([(dxi if j==i else Xf,Z(y),None) for j,(y,_) in enumerate(P)]+[V2f,V1f]+T)
        out[wh]=r
    return out

# ================= mu external
th6=[theta(m,1) for m in range(4)]
def mubar(A): q=-mu(A); q[5]=-1.5; return q
th6=[theta(m,1) for m in range(4)]
def grd(v,wh,nod,r0):
    d=abs(1-v); return circles([[((v,1.)[x],r0[m]*min((v,1.)[x],d),nod[m])] for m,x in enumerate(wh)])
def parts(kind,A,s,v,wh,rho=(.05,-.06),chi=np.zeros(6),nod=(5,5,4,4),legs=None,r=(.1,.1,.02,.025),split=False):
    """two explicit raised thetas (0,1) on top photon 1 at v; photon 2 bottom at 1. kind A,B,L"""
    kt=k1*(s/(AL*KT*KB)); q0,qi=(mu(A),mubar(A)) if legs is None else legs
    u1=min(1,abs(1-v)/v); R0=[x*abs(rho[0]) if i<2 else x for i,x in enumerate(r)]
    Gd,W=grd(v,wh,nod,R0); g=lambda ops:np.sum(corrG(ops,q0,qi,chi=chi)*W)
    V2f=(FV(bot2,k2),Z(1.),k2); V1f=(FV(top1,kt),Z(v),kt); V1i=(lift(boson0(top1,kt)),Z(v),kt); P=[v*(1+x*u1) for x in rho]
    T=lambda t:[({'b':lift,'r':raised,'x':lambda y:fuse_xi(lift(y))}[k](th6[m]),Gd[m],None) for m,k in enumerate(t)]
    if kind=='A': return g([V2f,V1i]+T('rrbb'))
    if kind=='B':
        dx=[(1+x) if v<.5 else None for x in rho]; XP=[(Xf,Z(x),None) for x in P]
        return g(XP+[V2f,V1i]+T('bbbb'))-sum((1+x)**2*g([(dxi if j==i else Xf,Z(P[j]),None) for j in (0,1)]+[V2f,V1f]+T('bbbb')) for i,x in enumerate(rho))
    a=g([V2f,V1f]+T('xrbb'))-g([(xi,Z(P[0]),None),V2f,V1f]+T('brbb'))
    b=-g([(Xf,Z(P[0]),None),V2f,V1f]+T('bxbb'))-g([(Xf,Z(P[0]),None),(xi,Z(P[1]),None),V2f,V1f]+T('bbbb'))
    return a+b
ALLW=list(itertools.product((0,1),repeat=4))
def dens(A,s,z,h,legs=None):
    """(Omega_A - R bare) z / (R f0), external mass h, density analytic in zeta near 0 and infinity"""
    chi=np.zeros(6); chi[0]=np.sqrt(h); q=legs or (mu(A),mubar(A)); kt=k1*(s/(AL*KT*KB)); R=164.6213378j*(s/(AL*KT*KB))**2
    a=sum(parts('A',A,s,z,w,chi=chi,legs=legs,r=(.02,.02,.02,.025)) for w in ALLW)
    b=corrG([(FV(bot2,k2),Z(1.),k2),(lift(boson0(bot1,kt)),Z(z),kt)],*q,chi=chi)
    return (a/R-b)*z*z/bareZ(s)
def mu_shift(A,s,h,legs=None,n=12):
    """int dz/z e^{-h|T|}(Omega_A - R bare)/f0 x 2s; the growing channel 1/zeta is continued, not cut"""
    tot=0
    for sg in (1,-1):
        f=lambda z:dens(A,s,z**sg,h,legs)
        zz=np.array([.004,.008,.012,.016,.02,.024,.028]); F=np.array([f(z) for z in zz]); M=zz[:,None]**np.arange(-1,6)[None]; sc=abs(M).max(0)
        c=np.linalg.solve(M/sc,F)/sc; am,a0=c[0],c[1]
        x,w=np.polynomial.legendre.leggauss(n); u=(x+1)/2
        tot+=sum(wi*z**(2*h-1)*(f(z)-am/z-a0) for z,wi in zip(u,w))+(2*am/(2*h-1)+(a0/h if h else 0))
    return tot*2*s

# ================= photon-collision face
gen = np.array([.3, .5, -.2, .6, .1, .4]); gen /= np.linalg.norm(gen)
OUT=(.45+.8j,1.9-.7j,.3-.9j)
def face(p,s,v,pro=(.03,-.034),r0=.004,chi=np.zeros(6),nu=5,q=None,only=None):
    """analytic in v near 1: inner changers at v+rho(1-v). returns Omega_F, Omega_B (dz forms), L (B->F chain: Omega_F-Omega_B=-dL/dz)"""
    kt=k1*(s/(AL*KT*KB)); e1=pol1[p]; th=[theta(m,1) for m in range(p)]; c=1-v
    P=[(v+r*c,(v+r*c)*(1-r)/v) for r in pro] if p else []
    V2m=(cmul(lift(boson(bot2))),Z(1.),k2); V2f=(FV(bot2,k2),Z(1.),k2); V2x=(fuse_xi(cmul(lift(boson(bot2)))),Z(1.),k2)
    V1f=(FV(e1,kt),Z(v),kt); V1i=(lift(boson0(e1,kt)),Z(v),kt); oF=oB=L=0; q=q or (wop(1),wop(-1))
    for wh in (itertools.product((0,1),repeat=p)):
        if p:
            ph=lambda n,m:np.exp(2j*np.pi*(np.arange(n)+.5+.13*m)/n); nd=[]
            G=np.meshgrid(*[(v,1.)[x]+abs(c)*r0*(1+.35*m)*ph(nu,m) for m,x in enumerate(wh)],indexing='ij',sparse=True); W=1.
            for m,x in enumerate(wh):
                rr=abs(c)*r0*(1+.35*m)*ph(nu,m); sh=[1]*p; sh[m]=-1; W=W*(1j*rr*2*np.pi/nu*((v,1.)[x]+rr)).reshape(sh)
        else: G,W=[],1.
        T=[(lift(t),G[m],None) for m,t in enumerate(th)]
        g=lambda ops:np.sum(corrG(ops,*q,chi=chi)*W)
        XO=[(Xf,Z(o),None) for o in OUT]; XP=[(Xf,Z(x),None) for x,_ in P]
        if only is None: oF+=g(XO[:1+len(P)]+[V2m,V1i]+T)
        oB+=g(XP+[V2f,V1i]+T)
        for i,(x,dx) in enumerate(P): oB-=dx*g([(dxi if j==i else Xf,Z(y),None) for j,(y,_) in enumerate(P)]+[V2f,V1f]+T)
        if only=='B': continue
        # chain F<-B: step0 X(g2)->X(out0); then inner p_i -> out_{i+1}
        st=g([(xi,Z(OUT[0]),None)]+XP+[V2m,V1f]+T)-g(XP+[V2x,V1f]+T)
        for i,(x,dx) in enumerate(P):
            base=XO[:i+1]+XP[i+1:]
            st+=g([(xi,Z(OUT[i+1]),None)]+base+[V2m,V1f]+T)-g([(xi,Z(x),None)]+base+[V2m,V1f]+T)
        L+=st
    return oB if only=='B' else np.array([oF,oB,L])
def laurent(p,s,r=.12,n=16,**k):
    f=[]; ph=np.exp(2j*np.pi*(np.arange(n)+.5)/n)
    for a in ph:
        t=r*a; v=(1-t)/(1+t); f.append(face(p,s,v,**k)[2]/(t*t)**s)
    f=np.array(f); return {m:np.mean(f*(r*ph)**(-m)) for m in range(-4,4)}

Dv = lambda f, v, h=1e-4: (f(v-2*h)-8*f(v-h)+8*f(v+h)-f(v+2*h))/12/h
Rf = lambda s: 164.6213378j*(s/(AL*KT*KB))**2       # one-photon theta^4 factor in this fixture, rechecked in test 2


def main():
    t0 = time.time(); lap = lambda m: print('%s  [%.0fs]' % (m, time.time()-t0), flush=True)
    # 1 ---------------------------------------------------------------- BRST exactness, all ghosts
    s = 2.34; kt = k1*(s/(AL*KT*KB)); zr = lambda x: np.array(np.sqrt(x+0j)); p, q_, p2 = .3+1.1j, -.6+.2j, -2.1+.4j
    V1, V2 = lift(boson(bot1)), lift(boson(bot2)); res = {}
    for nm, XX in (('full', Xop()), ('matter', Xop(ghost=False))):
        om = lambda a: corrG([(XX, zr(a), None), (XX, zr(p2), None), (cmul(V2), zr(1.), k2), (V1, zr(.37), kt)], wop(1), wop(-1))
        L = lambda v: corrG([(xi, zr(p), None), (XX, zr(p2), None), (cmul(V2), zr(1.), k2), (cmul(V1), zr(v), kt)], wop(1), wop(-1)) \
            - corrG([(xi, zr(q_), None), (XX, zr(p2), None), (cmul(V2), zr(1.), k2), (cmul(V1), zr(v), kt)], wop(1), wop(-1))
        res[nm] = abs(om(p)-om(q_)+Dv(L, .37))/abs(om(p)-om(q_))
    assert res['full'] < 1e-9 and res['matter'] > .1
    def null(a): return np.array([a[0], a[1], a[2], 1j*np.sqrt(a[0]**2+a[1]**2+a[2]**2)]+[0]*6, complex)
    K1, K2 = null((.5, .3, .7)), null((-.4, .8, .2)); e2 = np.zeros(10, complex); e2[:3] = [.3, 1., -.5]; e2[3] = -np.dot(e2[:3], K2[:3])/K2[3]
    P = [(ep(Xi_, -2*Ph_), Xi_-2*Ph_, [], Xi_)]; rat = []
    for XX in (Xop(), Xop(ghost=False)):
        f = lambda v, V: corrG([(XX, zr(p), None), (XX, zr(p2), None), (cmul(lift(boson(e2))), zr(1.), K2), (V, zr(v), K1)], wop(1), wop(-1))
        rat.append(max(abs(f(v, lift(boson(K1)))-Dv(lambda x: f(x, cmul(P)), v))/abs(f(v, lift(boson(K1)))) for v in (.37, 1.8)))
    assert rat[0] < 1e-9 and rat[1] > .5
    lap('1 two free changers: X(p)-X(q) is d/dv to %.0e with ghosts, fails by %.1f without; photon e->k is d/dv to %.0e, fails by %.1f without' % (res['full'], res['matter'], rat[0], rat[1]))
    # 2 ---------------------------------------------------------------- one photon, four theta
    b0 = corrG([(FV(bot1, k1), Z(1.), k1)], wop(1), wop(1)); th = [lift(t) for t in th6]; G, W = circles([[(1., .02*(1+.3*m), 6)] for m in range(4)]); r = []
    T = [(t, G[m], None) for m, t in enumerate(th)]
    for P3 in ((.3+1.1j, -2.1+.4j, 1.3j), (-.6+.2j, 1.7-.9j, .2-.5j)):
        r.append(np.sum(corrG([(Xf, Z(x), None) for x in P3]+[(cmul(lift(boson(top1))), Z(1.), k1)]+T, wop(1), wop(1))*W)/b0)
        r.append(np.sum(corrG([(Xf, Z(x), None) for x in P3[:2]]+[(FV(top1, k1), Z(1.), k1)]+T, wop(1), wop(1))*W)/b0)
    assert max(abs(x/Rf(AL*KT*KB)-1) for x in r) < 1e-6 and abs(abs(r[0])/(2*np.pi)**4-1.3**2/16) < 1e-7
    lap('2 W^2 F_top, free changers and every ghost term: top/bottom = kappa^2/16 (SWY 3.8/3.7), independent of their positions')
    # 3 ---------------------------------------------------------------- four theta: attached placements and their neck terms
    x, w = np.polynomial.legendre.leggauss(10); u = (x+1)/2; w = w/u           # int dz/z = 2 int dzeta/zeta = sum w/u: no factor 1/2 is missing
    for (p_, q, rais, wX, iX), want in (((4, 0, (0, 1), False, False), -2), ((4, 0, (0,), True, False), 0), ((2, 2, (), True, True), -2)):
        for s in (2.34, 3.3):
            f0 = bareZ(s); A = lambda v, g=True: sum(dressed(p_, q, s, rais, wX, iX, v, ghost=g, rp=.001, rm=.03).values())*v*v/f0
            assert abs(A(.3)/A(.3, False)-1) < 1e-12
            R = (10*A(1e-4)-A(1e-3))/9; kt = k1*(s/(AL*KT*KB))
            br = lambda v: corrG([(FV(bot2, k2), Z(1.), k2), (lift(boson0(bot1, kt)), Z(v), kt)], wop(1), wop(-1))*v*v/f0
            I = 2*s*sum(wi*(A(y)/R-br(y)) for a, wi in zip(u, w) for y in (a, 1/a)); ends = []
            for side in (-1, 1):
                v_ = []
                for sc in (.1, .05):
                    l = [sum(x_.sum() for x_ in Ldist(p_, q, s, rais, wX, iX, z**-side, nu=4, pro=(.3*sc, -.34*sc, .26*sc), rp=.002*sc, rm=.05*sc).values())/R/f0*2*s for z in (1e-2, 1e-3)]
                    v_.append((10*l[1]-l[0])/9)
                ends.append(2*v_[1]-v_[0])
            assert abs(I-want) < 1e-3 and abs(ends[0]-ends[1]-want) < 2e-2, (I, ends)
            print('   (%d,%d) theta raised %s w%d wbar%d s=%.2f: integral x2s %.4f ; primitive L(0)=%.3f L(inf)=%.3f' % (p_, q, rais, wX, iX, s, I.real, ends[0].real, ends[1].real))
    lap('3 attached changers: ghosts drop out of the density; N is the difference of the ghost primitive at the two necks')
    # 4 ---------------------------------------------------------------- local placement: top = constant x bottom at each v
    gen_ = gen; wst = 0
    for s, v, h, legs in ((.3, .4, 0., None), (2.34, .7, 0., None), (2.34, .7, 1., None), (1.5, .3, .3, 0), (1.5, .3, .3, 2)):
        chi = np.sqrt(h)*gen_; kt = k1*(s/(AL*KT*KB)); Q = (wop(1), wop(-1)) if legs is None else (mu(legs), mubar(legs)); y = []
        b = corrG([(FV(bot2, k2), Z(1.), k2), (lift(boson0(bot1, kt)), Z(v), kt)], *Q, chi=chi)
        for a in (.04, .02, .01): y.append(face(4, s, v, pro=(a, -1.1*a), r0=.13*a, chi=chi, q=Q, only='B')/b/Rf(s))
        wst = max(wst, abs((8*y[2]-6*y[1]+y[0])/3-1))
    assert wst < 2e-5
    lap('4 changers beside their own photon, all ghosts: top/bottom is the same constant at s=.3 to 2.34, chi=0 and not, W and mu outside; worst %.0e' % wst)
    # 5 ---------------------------------------------------------------- photon-collision face
    l0 = {}
    for s in (.4, 2.34):
        for p_, R in ((0, 1.), (4, Rf(s))): l0[s, p_] = {m: c/bareZ(s)/R*2*s for m, c in laurent(p_, s).items()}
    for p_ in (0, 4):
        assert max(abs(l0[.4, p_][m]-l0[2.34, p_][m]) for m in range(-4, 1)) < 1e-6 and max(abs(l0[.4, p_][m]) for m in (-4, -3, -2)) < 1e-6
        print('   %s: L = R/(2s) |t|^(2s) l(t), l = (%.4f)/t + (%.4f%+.4fi) + ..., same l for both orderings and at s=.4, 2.34' % ('bottom' if p_ == 0 else 'top   ', l0[.4, p_][-1].real, l0[.4, p_][0].real, l0[.4, p_][0].imag))
    s = 2.34; d = .15; x, w = np.polynomial.legendre.leggauss(8); f0 = bareZ(s)
    for p_, R in ((0, 1.), (4, Rf(s))):
        tot = 0; seg = []
        for sg in (1, -1):
            for a, wi in zip(x, w):
                t = sg*d*(a+1)/2; v = (1-t)/(1+t); o = face(p_, s, v); tot += abs(4*v/(1+t)**2)*d/2*wi*(o[0]-o[1])
            seg.append(sg*face(p_, s, (1-sg*d)/(1+sg*d))[2])
        c = [a/f0/R*2*s for a in (tot, -sum(seg))]; assert abs(c[0]+c[1]) < 1e-8 < abs(c[0])
        print('   %s: interior (face section minus local) %.6e, the two vertical segments %.6e, sum %.0e' % ('bottom' if p_ == 0 else 'top   ', c[0].real, c[1].real, abs(sum(c))))
    lap('5 a section that is local at the necks and {g1 g2 g*} at the collision, plus its segments, equals the local one; no constant left')
    # 6 ---------------------------------------------------------------- mu necks
    for s in (1., 1.5):
        f0 = bareZ(s)
        for A, want, pole in ((0, -2, 0), (1, -2, 0), (2, -2-4*s, 1), (3, -2-4*s, 1)):
            zz = np.array([.004, .008, .012, .016, .02, .024]); e_ = []
            for sg in (1, -1):
                F = np.array([sum(parts('L', A, s, z**sg, w_) for w_ in ALLW)/f0/Rf(s)*2*s for z in zz]); M_ = zz[:, None]**np.arange(-1, 5)[None]; sc = abs(M_).max(0)
                e_.append(np.linalg.solve(M_/sc, F)/sc)
            assert abs(e_[0][1]-e_[1][1]-want) < 2e-3 and abs(e_[1][0]+pole) < 1e-4 and abs(e_[0][0]) < 1e-4, (A, e_)
            if A in (0, 2): print('   p=2s=%g mu_%d outside: segment removes %.4f/p (%s), power piece %.3f/zeta' % (2*s, A, (e_[0][1]-e_[1][1]).real, '-2/p' if A == 0 else '-2/p-2', e_[1][0].real))
    s = 1.5; h = .3; chi = np.sqrt(h)*gen                                        # massive mu: the identity needs no extra term
    for A in (0, 2):
        Lz = lambda y: sum(parts('L', A, s, np.sqrt(y), w_, chi=chi) for w_ in ALLW)
        a, b = [sum(parts(k, A, s, .3, w_, chi=chi) for w_ in ALLW) for k in 'AB']; assert abs(a-b+Dv(Lz, .09)) < 1e-6*abs(a)
    for h in (0., .005, .01, .02):
        m = [mu_shift(A, 1.5, h)/3 for A in (0, 2)]; print('   direct integral with e^(-hT), p=3, mass h=%.3f: mu_0 %.5f, mu_2 %.5f' % (h, m[0].real, m[1].real))
        if h == 0: assert abs(m[0]+2/3) < 1e-5 and abs(m[1]+2/3+2) < 1e-5
    lap('6 the segment gives exactly +2/p and +2/p+2; massive mu included')
    # (an earlier draft of the table missed the second weight-0 operator at picture -3/2, c dc dxi d^2 xi e^{-7phi/2}S; this line caught it.
    #  The local identity uses pictures 0 and -1/2 only.)
    # 7 ---------------------------------------------------------------- operators that could spoil the local identity: ghost number 0, weight 0, k^2=0
    from fractions import Fraction as Fr
    def hmin(P, n): q = P-n; return Fr(n*n-3*n, 2)+(Fr(n*(n+1), 2) if n > 0 else Fr(n*(n-1), 2))-q*q/2-q+(Fr(5, 8) if P.denominator == 2 else Fr(1, 2) if q % 2 else 0)
    tab = {P: [(n, hmin(P, n)) for n in range(-6, 7) if hmin(P, n) <= 0] for P in (Fr(0), Fr(-1, 2), Fr(-1), Fr(1, 2), Fr(-3, 2))}
    assert tab == {Fr(0): [(0, 0)], Fr(-1, 2): [], Fr(-1): [(1, 0)], Fr(1, 2): [(0, 0)], Fr(-3, 2): [(1, 0), (2, 0)]}
    lap('7 picture 0: only e^{ikX}; -1/2: none; -1: only c d xi e^{-2phi}; +1/2: e^{phi/2}S (the R-neck wall)')
    print('ALL PASS')


if __name__ == '__main__':
    main()
