"""Referee check of THETA-DRESS (D390).  Own engine: lattice H1..H5, phi, bc, xi-eta with cocycles; the three c ghosts and the
eta e^phi part of each changer are kept, so vertical segments (xi in place of X) can be computed, not argued.
Photon 2 at zeta=1, photon 1 at zeta=v (z=zeta^2); thetas 0-3 dress photon 1, 4-7 photon 2.  Theta contours are circles:
'own' = round its own photon, 'other' = round the other photon, 'both'.  Unraised thetas 0-3 are integrated by 1D sums.
"""
import time
t0=time.time()
import itertools, numpy as np
np.seterr(all='ignore')
AL=2.0
G=np.array([1,1,1,1,1,-1,1,1.])
dot=lambda a,b: float(np.sum(G*a*b))
def cocycle():
    # mutual (anti)commutation: pi(qMp-pMq+q.p) = pi F_q F_p for a generating set
    gen=[];F=[]
    for i in range(5):
        e=np.zeros(8);e[i]=1;e[5]=-1;gen.append(e);F.append(0)          # psi e^-phi
    e=np.zeros(8);e[0]=1;e[5]=1;gen.append(e);F.append(0)
    for j in (6,7):
        e=np.zeros(8);e[j]=1;gen.append(e);F.append(1)
    for s in itertools.product((.5,-.5),repeat=5):
        if np.prod(np.sign(s))>0: gen.append(np.array(list(s)+[-.5,0,0]));F.append(1)
    Q=np.array(gen);F=np.array(F);D=(Q*G)@Q.T
    low=[(i,j) for i in range(6) for j in range(i)]
    for sg in itertools.product((-1,1),repeat=15):
        M=np.zeros((8,8))
        for (i,j),s in zip(low,sg): M[i,j]=s
        for r in (6,7):
            M[r,:5]=1;M[r,5]=-1
        M[7,6]=1
        A=Q@M@Q.T
        if np.allclose(np.exp(1j*np.pi*(A-A.T+D-np.outer(F,F))),1): return M
M=cocycle();assert M is not None
eps=lambda q,p: np.exp(1j*np.pi*(q@M@p))
PX=-.5j*np.sqrt(2/AL); GX=-.25
def E(**k):
    e=np.zeros(8)
    for a,b in k.items(): e[dict(phi=5,c=6,x=7)[a]]=b
    return e
def psi(i,s,phi=0,c=0):
    e=np.zeros(8);e[i]=s;e[5]=phi;e[6]=c;return e
# vectors: V[i,s] = coefficient of psi^{is} in V.psi ; s index 0:+,1:-
def V(*a):
    v=np.zeros((5,2),complex)
    for i,s,x in a: v[i,0 if s>0 else 1]+=x
    return v
vd=lambda a,b: np.sum(a[:,0]*b[:,1]+a[:,1]*b[:,0])
U=lambda i,s: V((i,-s,1.))
PS=[(i,s) for i in range(5) for s in (1,-1)]
gam=lambda c,q: (c*GX*eps(E(phi=2,c=-1,x=-1),q),q+E(phi=2,c=-1,x=-1),[])
def raiseR(terms):
    out=[]
    for c,q,ins in terms:
        for i,s in PS:
            p=psi(i,s,1)
            if abs(dot(p,q))<1e-9: out.append((c*PX*eps(p,q),p+q,ins+[U(i,s)]))
        out.append(gam(c,q))
    return out
def raisew(q,far=False):
    out=[]
    for i,s in PS:
        p=psi(i,s,1);d=dot(p,q)
        if (i<2 and abs(d-.5)<1e-9) or i>=2:
            out.append((PX,p,[U(i,s)]) if far else (PX*eps(p,q),p+q,[U(i,s)]))
    p=E(phi=2,c=-1,x=-1)
    out.append((-GX,p,[]) if far else gam(1.,q))
    return out
def raisemu(q):
    out=[]
    for i,s in PS:
        p=psi(i,s,1);d=dot(p,q)
        if (i<2 and abs(d-.5)<1e-9) or (i>=2 and abs(d)<1e-9): out.append((PX*eps(p,q),p+q,[U(i,s)]))
    return out+[gam(1.,q)]
def ph1(pol,c=0): return [(pol[i,0 if s>0 else 1],psi(i,s,-1,c),[]) for i,s in PS if abs(pol[i,0 if s>0 else 1])>1e-13]
def ph0(pol,k,c=0):
    q=psi(0,-1,-1,c);p=psi(0,1,1)
    out=[(PX*eps(p,q),E(c=c),[pol])]
    for (i,s),(j,t) in itertools.product(PS,PS):
        x=k[i,0 if s>0 else 1]*pol[j,0 if t>0 else 1]
        if abs(x)<1e-13 or (i,s)==(j,t): continue
        assert i!=j
        p,q=psi(i,s,1),psi(j,t,-1,c);out.append((PX*(-1j*AL)*x*eps(p,q),p+q,[]))
    for cc,q,_ in ph1(pol,1):
        if c: out.append(gam(cc,q))
    return out
def one(v,z,mom,chi):
    r=0
    if chi is not None:
        assert not(isinstance(z,str) and z=='m')
        c6=np.sum(v[2:,0]*chi[:,1]+v[2:,1]*chi[:,0])
        if abs(c6)>1e-14: r=r-1j*np.sqrt(AL)*c6*(1 if isinstance(z,str) else 1/z**2)
    for k,x in mom:
        kk=vd(v,k)
        if abs(kk)>1e-14: r=r+1j*AL*kk*(1/x if z in '0m' else -x if z=='inf' else -x/(z*(z**2-x**2))) if isinstance(z,str) else r-1j*AL*kk*x/(z*(z**2-x**2))
    return r
def two(v,z,w,y):
    a=v[:2,0]@w[:2,1]+v[:2,1]@w[:2,0]; b=v[2:,0]@w[2:,1]+v[2:,1]@w[2:,0]
    if isinstance(z,str): z,y=y,z;
    if isinstance(z,str): return -(AL/4)*a
    if isinstance(y,str) and y=='m': return -(AL/4)*a/z**3-(AL/2)*b/z**4          # normal dX at a mu end is regular, not classical
    if isinstance(y,str): return -(AL/4)*a*(1/z**3 if y=='0' else 1/z)
    r=0
    if abs(a)>1e-14: r=r-(AL/4)*a*(z/y+y/z)/(z**2-y**2)**2
    if abs(b)>1e-14: r=r-(AL/2)*b/(z**2-y**2)**2
    return r
def wick(ins,mom,chi):
    if not ins: return 1.
    (v,z),rest=ins[0],ins[1:];r=0;o=one(v,z,mom,chi)
    if not(np.isscalar(o) and o==0): r=o*wick(rest,mom,chi)
    for m in range(len(rest)):
        t=two(v,z,*rest[m])
        if not(np.isscalar(t) and t==0): r=r+t*wick(rest[:m]+rest[m+1:],mom,chi)
    return r
class Op:
    """terms, pos (scalar or 1d nodes), wt (None=fixed), k, inner flag"""
    def __init__(s,terms,pos,wt=None,k=None,inner=False): s.t=terms;s.z=pos;s.w=wt;s.k=k;s.inner=inner
def channels(lists,target):
    # prune with reachable sums from the right
    reach=[{tuple(np.zeros(8))}]
    for L in reversed(lists):
        S=set()
        for r in reach[-1]:
            for t in L: S.add(tuple(np.round(np.array(r)+t[1],3)+0.))
        reach.append(S)
    reach=reach[::-1]
    def rec(i,acc,pick):
        if i==len(lists):
            yield pick;return
        for t in lists[i]:
            n=acc+t[1]
            if tuple(np.round(target-n,3)+0.) in reach[i+1]: yield from rec(i+1,n,pick+[t])
    yield from rec(0,np.zeros(8),[])
def corr(ops,q0,qinf,w0=False,winf=False,chi=None,xi=None,xc=None):
    """ops ordered from infinity to zero. xi=(p,q): inserts xi(p)-xi(q) leftmost; each p is '0','inf' or op index.
    Returns the correlator integrated over all thetas."""
    mu=abs(abs(q0[5])-.5)<1e-9
    near=(raisemu(q0) if mu else raisew(q0)) if w0 else [(1.,q0,[])]
    far=raisew(qinf,True) if winf else [(1.,np.zeros(8),[])]
    tgt=np.zeros(8);tgt[5]=-2;tgt[6]=3
    gr=[m for m,o in enumerate(ops) if o.w is not None and not o.inner];ng=len(gr)
    Z=[]
    for m,o in enumerate(ops):
        if m in gr:
            sh=[1]*ng;sh[gr.index(m)]=-1;Z.append(o.z.reshape(sh))
        elif o.inner: Z.append(None)
        else: Z.append(np.array(o.z+0j).reshape([1]*ng))
    W=1.
    for m in gr:
        sh=[1]*ng;sh[gr.index(m)]=-1;W=W*(ops[m].w*2*ops[m].z).reshape(sh)
    mom=[(o.k,Z[m]) for m,o in enumerate(ops) if o.k is not None]
    lists=([[(1.,E(x=1),[])]] if xi else [])+[far]+[o.t for o in ops]+[near]
    off=1 if xi else 0
    tg=tgt-qinf
    cache={};wc={};res=0;n=len(ops)
    for ch in channels(lists,tg):
        f=1.;acc=ch[-1][1].copy()
        for t in ch: f=f*t[0]
        for t in ch[-2::-1]:
            f=f*eps(t[1],acc);acc=acc+t[1]
        qs=[t[1] for t in ch[off+1:]];qn=qs[-1]
        A=f
        if xi:
            # locate eta
            full=ch[1:];loc=[i for i,t in enumerate(full) if t[1][7]==-1]
            if len(loc)!=1: continue
            l=loc[0]
            def zz(p): return None if p=='inf' else 0. if p=='0' else Z[p]**2
            if l==0: 
                # eta at infinity: 1/(p-y)->(p-q)/y^2, needs c content; keep leading separately
                assert 'inf' not in xi
                zp=[0. if x is None else zz(x) for x in xi]
                A=A*(-(zp[0]-zp[1]))
            else:
                y=0. if l==len(full)-1 else Z[l-1]**2
                g=0.
                for sgn,x in ((1,xi[0]),(-1,xi[1])):
                    p=None if x is None else zz(x)
                    if p is not None: g=g+sgn/(p-y)
                A=A*g
        if xc is not None:                                      # op #xc is c dxi; the single eta sits elsewhere
            full=ch[off:];l=[i for i,t in enumerate(full) if t[1][7]==-1]
            if len(l)!=1: continue
            l=l[0]
            A=A if l==0 else A/(Z[xc]**2-(0. if l==len(full)-1 else Z[l-1]**2))**2
            if l<xc+1: A=-A                                     # eta to the left of xi
        K=G.copy();K[7]=0
        D=lambda a,b: int(round(2*np.sum(K*a*b)))
        for m in range(n):
            if ops[m].inner: continue
            r=D(qs[m],qn)
            if r: A=A*Z[m]**r
            for l in range(m+1,n):
                if ops[l].inner: continue
                r=D(qs[m],qs[l]);assert r%2==0
                if r: A=A*(Z[m]**2-Z[l]**2)**(r//2)
        for m in range(n):
            if not ops[m].inner: continue
            key=(m,D(qs[m],qn),tuple(0 if l==m else D(qs[m],qs[l])//2 for l in range(n)))
            if key not in cache:
                x=ops[m].z.reshape((-1,)+(1,)*ng);h=(ops[m].w*2*ops[m].z).reshape(x.shape)*x**key[1]
                for l in range(n):
                    if key[2][l]:
                        assert not ops[l].inner
                        d=(x**2-Z[l][None]**2)*(1 if m<l else -1);h=h*d**key[2][l]
                cache[key]=np.sum(h,axis=0)
            A=A*cache[key]
        ins=[(v,Z[m]) for m in range(n) for v in ch[off+1+m][2]]+[(v,'m' if mu else '0') for v in ch[-1][2]]+[(v,'inf') for v in ch[off][2]]
        wk=tuple((id(z) if not isinstance(z,str) else z,v.tobytes()) for v,z in ins)
        if wk not in wc: wc[wk]=wick(ins,mom,chi)
        res=res+np.sum(A*wc[wk]*W)
    for (ka,za),(kb,zb) in itertools.combinations(mom,2):
        kk=vd(ka,kb)
        if abs(kk)>1e-14: res=res*(((za-zb)/(za+zb))**2)**(AL*kk)
    return complex(np.ravel(res)[0]) if np.size(res) else 0j
S6=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
def spin(a,b,A,sg,c=0): return [(1.,np.array([.5*a,.5*b]+[.5*sg*x for x in S6[A]]+[-.5,c,0]),[])]
theta=lambda A,al: spin(al,al,A,1)
lam=lambda A,al: spin(al,-al,A,-1)
wq=lambda al: np.array([.5*al,-.5*al,0,0,0,-1,1,0.])
muq=lambda A: np.array([0,0]+[.5*x for x in S6[A]]+[-.5,1,0])
def circ(c,r,n,ph=.5):
    a=np.exp(2j*np.pi*(np.arange(n)+ph)/n);return c+r*a, r*a/n          # includes dz/(2 pi i)
def join(*L): return np.concatenate([x[0] for x in L]),np.concatenate([x[1] for x in L])
KT,KB=1.3,.9
k1,k2=V((0,-1,KT)),V((0,1,KB))
B1,B2,T1,T2=V((1,1,1.)),V((1,-1,1.)),V((1,-1,1.)),V((1,1,1.))

class Pair:
    """photon2 at zeta=1, photon1 at zeta=v. rth: raised thetas 0-3 (+, photon1), 4-7 (-, photon2).
    rph=(ph1 raised, ph2 raised); local=True: raised theta contours only round their own photon."""
    def __init__(s,S,p=0,q=0,rth=(),rph=(1,1),w0=False,winf=False,local=False,n=(8,8),r=(.12,.4),chi=None,fac=(1,)*8,con=None):
        s.__dict__.update(S=S,p=p,q=q,rth=rth,rph=rph,w0=w0,winf=winf,local=local,n=n,r=r,chi=chi,fac=fac,con=con or {})
        s.kt=k1*(S/(AL*KT*KB))
        s.P1=T1 if p else B1; s.P2=T2 if q else B2
        s.ths=[(A,1) for A in range(p)]+[(A,-1) for A in range(q)]
        s.ids=list(range(p))+[4+A for A in range(q)]
    def ops(s,v,c1=0,drop=(),extra=()):
        d=min(abs(1-v),1.)
        o=[Op(ph0(s.P2,k2,1) if s.rph[1] else ph1(s.P2,1),1.,None,k2),Op(ph0(s.P1,s.kt,c1) if s.rph[0] else ph1(s.P1,c1),v,None,s.kt)]
        for (A,al),m in zip(s.ths,s.ids):
            ra=m in s.rth
            # inner = free: all (+) unraised (not in extra)
            inner=(not ra) and m not in extra and al>0
            r=(s.r[0] if al>0 else s.r[1])*(s.fac[A] if al>0 else s.fac[4+A]);n=s.n[0] if al>0 else s.n[1]
            a=circ(v,r*min(v,d),n,.5+.13*A);b=circ(1.,r*min(1,d),n,.5+.13*A)
            c=s.con.get(m,'own' if s.local else 'both');z,w=join(a,b) if c=='both' else (a if (al>0)==(c=='own') else b)
            o.append(Op(raiseR(theta(A,al)) if ra and m not in drop else theta(A,al),z,w,None,inner))
        return o
    def D(s,v):
        "dz1/z1-type density: returns integrand of dv/v"
        return corr(s.ops(v),wq(1),wq(-1),s.w0,s.winf,s.chi)*2*v*v
def Gfun(P,v,tid,w=None):
    """descendant: theta #tid keeps xi instead of X; photon 1 unintegrated. returns G with D-part = v dG/dv"""
    o=P.ops(v,1,drop=(tid,),extra=(tid,))
    return corr(o,wq(1),wq(-1),P.w0,P.winf,P.chi,xi=(2+P.ids.index(tid),None))
def nodes(N,S):
    x,w=np.polynomial.legendre.leggauss(N);u=(x+1)/2;w=w/2
    return 1-(1-u)**2,w*2*(1-u)
bareP=lambda S: Pair(S)
def lim0(f,e=2e-3):
    a=[f(e/2**k) for k in range(5)]
    for m in range(1,5): a=[(2**m*a[i+1]-a[i])/(2**m-1) for i in range(len(a)-1)]
    return a[0]
def N_of(P,N=16,ref=None):
    """returns (remainder x 2s, residue ratio). residue from v->0 channel."""
    b=ref or bareP(P.S);f0=lim0(b.D);R=lim0(P.D)
    v,w=nodes(N,P.S);I=0
    for y,wi in zip(v,w): I+=wi/y*((P.D(y)+P.D(1/y))/R-(b.D(y)+b.D(1/y))/f0)
    return I*2*P.S,R/f0

def bot(y,A,al,a,X,chi=None):
    o=[Op(ph0(B1,k1,1) if 'p' in X else ph1(B1,1),1.,None,k1),Op(raiseR(lam(A,al)) if 'l' in X else lam(A,al),1j*y)]
    return corr(o,muq(A),wq(a),'m' in X,'w' in X,chi)
def top(y,A,al,a,X,th,chi=None,both=False,n=(12),r=.05,fac=(1,2,1.5,1.5)):
    o=[Op(ph0(T1,k1,1) if 'p' in X else ph1(T1,1),1.,None,k1),Op(raiseR(lam(A,al)) if 'l' in X else lam(A,al),1j*y)]
    for B in range(4):
        z,w=circ(1.,r*fac[B],n,.5+.13*B)
        o.append(Op(raiseR(theta(B,1)) if B in th else theta(B,1),z,w,None,B not in th))
    return corr(o,muq(A),wq(a),'m' in X,'w' in X,chi)

XM=[(PX,psi(i,s,1),[U(i,s)]) for i,s in PS]                 # -1/2 e^phi G at a free point
XC=[(1.,E(c=1,x=1),[])]                                     # c dxi
XE=[(GX,E(phi=2,c=-1,x=-1),[])]                             # -1/4 [e^{2phi} d(eta) b + d(e^{2phi} eta b)]
def free(pol,k,p,ths,n=14,r=.1,fac=(1,2,1.5,1.5),ends=None,extra=()):
    """W^2 F disc, photon in picture -1, every changer at a free point p_i (zeta), all ghost terms."""
    tail=[Op(ph1(pol,1),1.,None,k)]+list(extra)
    for A in ths:
        z,w=circ(1.,r*fac[A],n,.5+.13*A);tail.append(Op(theta(A,1),z,w,None,True))
    f=lambda T,q: corr([Op(t,x) for t,x in zip(T,q)]+tail,*(ends or (wq(1),wq(1))))
    m=f([XM]*len(p),p);g=0
    for i,j in itertools.permutations(range(len(p)),2):
        T=[XM]*len(p);T[i]=XC;T[j]=XE;xi=p[i]**2;y0=p[j]**2
        # derivative in z_j by a small circle; eta-only derivative analytically
        N=10;rho=.05*abs(y0);a=rho*np.exp(2j*np.pi*(np.arange(N)+.5)/N)
        h=lambda y: -1/(xi-y)**2
        fs=[]
        for d in a:
            q=list(p);q[j]=p[j]*np.sqrt(1+d/y0);fs.append(f(T,q)*h(y0+d))
        d1=np.mean(np.array(fs)/a);g+=d1+f(T,p)*(-2/(xi-y0)**3)
    return m,g

S=2.34
b=Pair(S);f0=lim0(b.D)
chi=np.array([[.3,.2],[.5,-.1],[.1+.2j,.4]])
ok=lambda x,t,m: (_ for _ in ()).throw(AssertionError((m,x))) if not x<t else x
facs=(1,2,1.5,1.5)*2

print('1 one photon: top/bottom = -i kappa^2 for every placement, chi=0 and chi!=0')
b0=corr([Op(ph0(B1,k1,1),1.,None,k1)],wq(1),wq(1));bad=0
for X in (dict(w0=True),dict(winf=True)): bad=max(bad,abs(corr([Op(ph1(B1,1),1.,None,k1)],wq(1),wq(1),**X)/b0-1))
def top1(th,w0,winf,phr,c):
    o=[Op(ph0(T1,k1,1) if phr else ph1(T1,1),1.,None,k1)]
    for A in range(4):
        z,w=circ(1.,.1*facs[A],14,.5+.13*A);o.append(Op(raiseR(theta(A,1)) if A in th else theta(A,1),z,w,None,A not in th))
    return corr(o,wq(1),wq(1),w0,winf,c)
for a in (((0,1),0,0,1),((0,),1,0,1),((2,),0,1,1),((0,),1,1,0),((0,1),1,0,0),((0,1,2),0,0,0)):
    for c in (None,chi): bad=max(bad,abs(top1(*a,c)/b0/(-1j*KT**2)-1))
print('  six changer sets, worst departure',ok(bad,1e-9,'one')," -> a_H = 0")

print('2 W mu lambda F_top: ratio to bottom with the same end changers, at each lambda position')
bad=0;cnt=0
for A in range(4):
    for al,a in itertools.product((1,-1),(1,-1)):
        for y in (.02,.4,1.,3.,50.):
            for c in (None,chi):
                for X,th,ref in (('p',(0,1),'p'),('p',(2,3),'p'),('pw',(0,),'w'),('w',(0,1),'w'),('pl',(3,),'l'),('l',(0,2),'l'),('pm',(0,),'m'),('m',(1,2),'m')):
                    if c is not None and 'm' in X: continue        # changer on an off-shell mu end is singular
                    B=bot(y,A,al,a,ref,c)
                    if abs(B)<1e-12: continue
                    cnt+=1;bad=max(bad,abs(top(y,A,al,a,X,th,c)/B/(-1j*KT**2)-1))
assert cnt>50
print('  %d cases (changers on photon, w, lambda, mu, theta), worst'%cnt,ok(bad,1e-9,'odd'),' -> b_odd = 0')
def edge(y,c,sh,n=60):
    o=[Op(ph0(T1,k1,1),1.,None,k1),Op(lam(2,1),1j*y)]
    for B in range(4):
        u=np.tan((np.arange(n)+.5+.13*B)*np.pi/n-np.pi/2+1j*sh*(1+.2*B))
        o.append(Op(raiseR(theta(B,1)) if B<2 else theta(B,1),1j*u,-(1+u**2)*1j*np.pi/n/(2j*np.pi),None,B>1))
    return corr(o,muq(2),wq(1),False,False,c)
bad=max(abs(edge(y,c,s)/bot(y,2,1,1,'p',c)/(-1j*KT**2)-1) for y in (.4,2.) for c in (None,chi) for s in (.25,-.25))
print('  theta on the edge, passing lambda and the mu end on either side, chi=0 and chi!=0:',ok(bad,1e-9,'edge'))

print('   ghosts: every changer at a free point, photon in picture -1')
bad=gh=0
for p in ((.3+.2j,2.1+.4j,.5j),(1.7-.3j,.45+.1j,3.1j),(.05j,5.,2.+2j)):
    m,g=free(T1,k1,p,range(4));bad=max(bad,abs((m+g)/b0/(-1j*KT**2)-1));gh=max(gh,abs(g/b0))
    for y in (.1,2.):
        m,g=free(T1,k1,p,range(4),ends=(muq(2),wq(1)),extra=[Op(lam(2,1),1j*y)]);assert abs(m)>1e-6;gh=max(gh,abs(g/m))
print('  W^2F_top from three free changers, departure',ok(bad,1e-9,'free'),'; ghost part of W^2F_top and W mu lambda F_top',ok(gh,1e-12,'gh'),'(each changer must absorb one k)')

print('3 two photons, changers local to each photon: dressed/bottom at the SAME v, SAME end changers, no integral')
kv=(S/(AL*KB))**2
P1=(dict(),dict(rth=(0,1),fac=facs,n=(14,14),r=(.1,.2)),dict(rth=(0,1,4,5),n=(7,7),r=(.03,.03),fac=(1,3,2,2)*2))
P2=(dict(rph=(0,0),w0=True,winf=True),dict(rth=(0,),rph=(1,0),w0=True,winf=True,n=(14,14)),dict(rth=(0,4),w0=True,winf=True,n=(5,8),r=(.01,.2)))
P3=(dict(rph=(0,0),w0=True,winf=True),dict(rth=(0,1),rph=(0,0),w0=True,winf=True,fac=facs,n=(14,14),r=(.1,.2)),dict(rth=(0,1,4,5),rph=(0,0),w0=True,winf=True,n=(7,7),r=(.03,.03),fac=(1,3,2,2)*2))
for nm,(kb,km,kt) in (('I  (photons, thetas)',P1),('II (w, wbar, thetas, photons)',P2),('III(w, wbar, thetas)',P3)):
    w1=w2=0
    for v in (.03,.3,.6,1/.6,1/.3,30.):
        for c in (None,chi):
            B=Pair(S,**kb,chi=c).D(v)
            w1=max(w1,abs(Pair(S,4,0,**km,local=True,chi=c).D(v)/B/(-1j*kv)-1));w2=max(w2,abs(Pair(S,4,4,**kt,local=True,chi=c).D(v)/B/(-kv*KB**2)-1))
    B=[lim0(Pair(S,**kb,chi=c).D) for c in (None,chi)]
    print('  %-31s top-bottom %.0e, top-top (eight theta) %.0e; chi^2 in the w residue %.0e, at v=.4 %.3f'%(nm,ok(w1,1e-6,nm),ok(w2,1e-4,nm),ok(abs(B[1]/B[0]-1),1e-9,nm),abs(Pair(S,**kb,chi=chi).D(.4)/Pair(S,**kb).D(.4)-1)))
print('  -> Delta b = 0 and Delta c = 0, so Delta A\'(0) - Delta B(0) = 0 in each placement')

print('3b the same discs with ALL ghost terms: move one changer from a theta to a free point p; density change = dG/dv')
def move(P,tid,p,v,h=2e-3):
    i=2+P.ids.index(tid);rs=tuple(P.rth);o=P.ops(v,0,drop=(tid,),extra=rs);a=(wq(1),wq(-1),P.w0,P.winf)
    m=corr([Op(XM,p)]+o,*a)*2*v;g=corr([Op(XC,p)]+o,*a,xc=0)*2*v;d=P.D(v)/v
    F=lambda x:corr([Op([(1.,np.zeros(8),[])],p)]+P.ops(x,1,drop=(tid,),extra=rs),*a,xi=(0,i+1))
    dg=(8*(F(v+h)-F(v-h))-(F(v+2*h)-F(v-2*h)))/(12*h)
    return abs(g/d),abs((m-d)/dg-1),abs((m+g-d)/dg-1)
for nm,P,t in (('(4,0) I   th1',Pair(S,4,0,**P1[1],local=True),1),('(4,0) II  th0',Pair(S,4,0,**P2[1],local=True),0),
               ('(4,4) II  th4',Pair(S,4,4,rth=(0,4),w0=True,winf=True,local=True,n=(5,7),r=(.005,.1)),4),
               ('(4,4) II  th0',Pair(S,4,4,rth=(0,4),w0=True,winf=True,local=True,n=(7,5),r=(.1,.005)),0)):
    for p,v in ((.2+.3j,.45),(.5+1.1j,.45)):
        g,wo,wi=move(P,t,p,v);print('  %s -> p=%s: ghost part %.2f of the density; identity fails by %.0e without ghosts, %.0e with'%(nm,p,g,wo,ok(wi,1e-4,nm)))
        assert wo>.05

print('4 the wall: N = (dressed - bare) x 2s after the v integral')
x,w=np.polynomial.legendre.leggauss(8);u=(x+1)/2
print('  THETA-DRESS rule u=(x+1)/2, w=w/u on int_0^1 du/u * u (exact 1):',np.sum(w/u*u),' -> the N printed there are twice the true ones')
assert abs(np.sum(w)-2)<1e-12
kw=dict(rth=(0,4),w0=True,winf=True,n=(4,7),r=(.01,.2))
rows=[('bottom-bottom, w wbar',0,0,dict(rph=(0,0),w0=True,winf=True),0,2.34,14),
 ('(4,0) th0* th1*, both',4,0,dict(rth=(0,1),n=(12,12),fac=facs,r=(.1,.2)),-1,2.34,14),
 ('(4,0) th0* th1*, own',4,0,dict(rth=(0,1),n=(12,12),fac=facs,r=(.1,.2),local=True),0,2.34,14),
 ('(4,0) th0* w* wbar*, both',4,0,dict(rth=(0,),rph=(1,0),w0=True,winf=True,n=(12,12)),-2,2.34,14),
 ('(4,4) th0* th4* w* wbar*, both',4,4,kw,-2,2.05,8),
 ('(4,4) same, own',4,4,dict(kw,local=True),0,2.05,8),
 ('(4,4) th0145*, own',4,4,dict(rth=(0,1,4,5),n=(6,6),r=(.03,.03),fac=(1,3,2,2)*2,local=True),0,2.05,8)]
for nm,p,q,k,ex,s,N in rows:
    n_,R=N_of(Pair(s,p,q,**k),N);ok(abs(n_-ex),2e-3,nm)
    print('  %-32s s=%.2f  N=%.5f (expect %d); constant left over %.0e of the residue'%(nm,s,n_.real,ex,abs(n_-ex)/2/s))
b2=Pair(2.05);c=3e-4                                # plant the D394 contact: constant c x residue
n_,_=N_of(Pair(2.05,4,4,rth=(0,1,4,5),n=(6,6),r=(.03,.03),fac=(1,3,2,2)*2,local=True),8)
print('  planted contact 3e-4 of the residue reads',(n_.real+2*2.05*c)/(2*2.05));assert abs(n_)<.2*2*2.05*c

print('5 vertical segments: dressed density = v dG/dv pointwise, G from xi in place of X; N from G at v->0, infinity')
der=lambda g,v,h=3e-3: (8*(g(v+h)-g(v-h))-(g(v+2*h)-g(v-2*h)))/(12*h)
def seg(nm,P,a,bb,R,s,v=.45):
    import copy
    i=lambda m:2+P.ids.index(m)
    g=lambda x:corr(P.ops(x,1,drop=(a,),extra=(a,) if bb is None else (a,bb)),wq(1),wq(-1),P.w0,P.winf,None,xi=(i(a),None if bb is None else i(bb)))
    d2=0
    if bb is not None: Q=copy.copy(P);Q.rth=tuple(bb if m==a else m for m in P.rth);d2=Q.D(v)/v
    d=P.D(v)/v;e=1e-3;r=abs(der(g,v)/(d-d2)-1);ok(r,1e-4,nm);ok(abs(d2/d),1e-4,nm)
    n_=(2*g(2/e)-g(1/e)-2*g(e/2)+g(e))*2*s/R
    print('  %-40s pointwise %.0e, N=%.5f'%(nm,r,n_.real));return n_
tot=0
for s in (2.34,3.1):
    R=-1j*(s/(AL*KB))**2*lim0(Pair(s).D);k=dict(rth=(0,1),n=(14,14),r=(.1,.2),fac=facs)
    T=seg('(4,0) s=%.2f th0* round photon 2'%s,Pair(s,4,0,**k,con={0:'other'}),0,None,R,s)+seg('(4,0) s=%.2f th1* round photon 2'%s,Pair(s,4,0,**k,con={1:'other',0:'own'}),1,None,R,s)
    ok(abs(T+1),1e-3,'sum')
for s in (1.4,2.34):
    R=-(s/(AL*KB))**2*KB**2*lim0(Pair(s).D);T=0
    for j,both in ((5,()),(6,(5,)),(7,(5,6))):
        con={i:'own' for i in range(8)};con[j]='other';con.update({x:'both' for x in both})
        T+=seg('(4,4) s=%.2f th%d round photon 1, X th4->th%d'%(s,j,j),Pair(s,4,4,rth=(0,4),w0=True,winf=True,n=(5,8),r=(.01,.2),con=con),4,j,R,s)
    print('  (4,4) s=%.2f total N=%.5f'%(s,T.real));ok(abs(T+2),1e-3,'sum4')

print('6 loop powers and I')
import sympy as sp
h,P_,c1,c2,aH,e1,e2,bo,wg=sp.symbols('h P c1 c2 a_H eps1 eps2 b_odd w')
g=sp.symbols('x1:7');
LB=-2*sp.log(h-c1*P_);LF=2*sp.log(h*(1+c2*P_)**2)            # NS doublet; four mu with mass chi.Sigma(1+c2 P), det^(1/2)-normalised
assert sp.simplify(sp.diff(LB,P_).subs(P_,0)-2*c1/h)==0 and sp.simplify(sp.diff(LF,P_).subs(P_,0)-4*c2)==0
I=-(bo+3*aH)+20*(1-wg)*e1+(10*wg-9)*e2
assert sp.expand(I.subs(e1,e2/2)-(e2-bo-3*aH))==0 and I.subs({bo:0,aH:0,e1:0,e2:0})==0
print('  pair vertex: NS trace ~1/h, mu trace ~h^0 (one further h); I = eps2 - b_odd - 3 a_H = 0')
print('all checks passed in %.0f s'%(time.time()-t0))
