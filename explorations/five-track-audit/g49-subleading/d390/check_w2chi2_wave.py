"""D390 W2CHI2-WAVE: one real soft dilaton on W2chi2 and W4F. alpha'=2, h=0. About 15 s, one process.
Waves integrate to y d/dy with the factor FP=-1/(4 pi). The W4F engine lives in long_w2chi2_wave.py."""
import os, sys, time
os.environ.setdefault('OMP_NUM_THREADS','1'); sys.dont_write_bytecode=True; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, io, contextlib
from scipy.special import roots_legendre
T0=time.time()
# ---- engine for {w+,w,chi,chi,wave}: zeta=sqrt z, singlet part ----
DM=np.array([1.]*4+[-1.]*6)
E10=np.eye(10,dtype=complex)
# a field = ('p',zeta) ordinary point, ('0',), ('oo',)
class S:
    def __init__(s,pts,mom,v=None):
        """pts: name->zeta array (or '0','oo'); mom: name->chiral momentum; v: displacement/(2 pi) of D(-1)"""
        s.p=pts; s.m=mom; s.v=v; s.N=max(len(np.atleast_1d(x)) for x in pts.values() if not isinstance(x,str)); s.c={}
    def ff(s,i,j):                                  # psi psi, (N,D)
        if ('f',i,j) in s.c: return s.c['f',i,j]
        u,v=s.p[i],s.p[j]
        if isinstance(u,str) or isinstance(v,str):
            U,V=[x if isinstance(x,str) else 'x' for x in (u,v)]
            r={('oo','0'):lambda:.5,('0','oo'):lambda:-.5,('0','x'):lambda:-1/(2*v),('oo','x'):lambda:1/(2*v),('x','0'):lambda:1/(2*u),('x','oo'):lambda:-1/(2*u)}[U,V]()
            r=(r,0)
        else: d=u*u-v*v; r=((u*u+v*v)/(2*u*v*d),1/d)
        s.c['f',i,j]=r; return r
    def bb(s,i,j):
        u,v=s.p[i],s.p[j]
        if isinstance(v,str): u,v=v,u
        if isinstance(u,str):
            if isinstance(v,str): return (.5 if u!=v else None,0)
            return (1/(2*v**3),0) if u=='0' else (1/(2*v),0)
        d=(u*u-v*v)**2; return ((u*u+v*v)/(2*u*v*d),1/d)
    def mean(s,i,b):
        u=s.p[i]; t=0
        for j,k in s.m.items():
            kn,kd=b[:4]@k[:4],b[4:]@k[4:]
            if j==i:
                t=t-kn/(2*u*u); continue
            v=s.p[j]
            if isinstance(u,str): t=t+(-kn/v if u=='0' else kn*v)
            else: d=u*u-v*v; t=t+kn*v/(u*d)+kd/d
        if s.v is not None and not isinstance(u,str): t=t+(b[4:]@s.v[4:])/(u*u)
        return t
    def pf(s,f):                                    # f: list of (point, vec); same-point contractions omitted
        if len(f)%2: return 0.
        if not f: return 1.
        t=0.
        i,a=f[0]
        for r in range(1,len(f)):
            j,b=f[r]
            if i==j: continue
            x,y=a[:4]@b[:4],a[4:]@b[4:]
            if x==0 and y==0: continue
            n,d=s.ff(i,j); c=x*n+y*d
            if np.isscalar(c) and c==0: continue
            q=s.pf(f[1:r]+f[r+1:])
            if np.isscalar(q) and q==0: continue
            t=t+(-1)**(r-1)*c*q
        return t
    def hf(s,b):
        if not b: return 1.
        i,a=b[0]; t=s.mean(i,a)*s.hf(b[1:])
        for r in range(1,len(b)):
            j,c=b[r]; x,y=a[:4]@c[:4],a[4:]@c[4:]
            if x==0 and y==0: continue
            n,d=s.bb(i,j); t=t+(x*n+y*d)*s.hf(b[1:r]+b[r+1:])
        return t
def val(s,terms):
    """terms: list of operators, each a list of alternatives (bosons,fermions); ordered product"""
    import itertools
    t=0
    for ch in itertools.product(*terms):
        B=sum((c[0] for c in ch),[]); F=sum((c[1] for c in ch),[])
        f=s.pf(F)
        if np.isscalar(f) and f==0: continue
        t=t+f*s.hf(B)
    return t
def raised(pt,L,k): return [([(pt,L)],[]),([],[(pt,k),(pt,L)])]
def rw(pt): return [([(pt,E10[m])],[(pt,E10[m])]) for m in range(4)]
def density(th,t1,t2,q,pol,chi1,chi2,pic):
    """per dt1 dt2 dtheta with the wave at t=0. chi at -e^{t}. pic: which two hard legs are raised: 'cc','ww','wc'(w-dagger at 0 and chi1)"""
    th,t1,t2=np.broadcast_arrays(*[np.asarray(x,float) for x in (th,t1,t2)]); sh=th.shape; th,t1,t2=[x.ravel() for x in (th,t1,t2)]
    z=np.exp(.5j*th); pts={'a':z,'b':1/z,'1':1j*np.exp(t1/2),'2':1j*np.exp(t2/2),'0':'0','oo':'oo'}; Dq=DM*q
    x1,x2=-np.exp(t1),-np.exp(t2)
    s=S(pts,{'a':q,'b':Dq}); out=0
    for L,R in pol:
        W=[raised('a',L,q),raised('b',DM*R,Dq)]
        if pic=='cc': out=out+val(s,W+[[([('1',chi1)],[])],[([('2',chi2)],[])]])
        elif pic=='ww': out=out+val(s,[rw('oo')]+W+[[([],[('1',chi1)])],[([],[('2',chi2)])],rw('0')])/(x1-x2)
        elif pic=='wc':                              # ghosts e^-phi at 2 and at infinity -> 1 (times power from weight): see note
            out=out+val(s,W+[[([('1',chi1)],[])],[([],[('2',chi2)])],rw('0')])
    a=(q[:4]@q[:4]).real
    return (out*np.sin(th/2)**(2*a)*x1*x2).reshape(sh)      # |z|=1
def unm(t,chi1,chi2): return (chi1@chi2)/(4*np.sinh(t/2)**2)
def kin(a,seed=1,ref='tangent',ang=None):
    rng=np.random.default_rng(seed); n=rng.normal(size=4); n/=np.sqrt(n@n); d=rng.normal(size=6); d/=np.sqrt(d@d)
    q=np.r_[np.sqrt(a)*n,1j*np.sqrt(a)*d].astype(complex)
    n2=rng.normal(size=4); n2-=n*(n2@n); n2/=np.sqrt(n2@n2)
    d2=rng.normal(size=6); d2-=d*(d2@d); d2/=np.sqrt(d2@d2)
    l=np.r_[n+1j*n2,np.zeros(6)] if ref=='tangent' else np.r_[np.zeros(4),d/1j+d2]
    l=l.astype(complex)/(l@q)
    return q,l,[(E10[i],E10[i]) for i in range(10)]+[(-q,l),(-l,q)],np.r_[np.zeros(4),d]+0j,np.r_[np.zeros(4),d2]+0j
# displaced brane: second order in v vs integral of cc
def disp(th,q,pol,v):
    z=np.exp(.5j*th); Dq=DM*q; a=(q[:4]@q[:4]).real
    def f(e):
        s=S({'a':z,'b':1/z},{'a':q,'b':Dq},v=e*v); o=0
        for L,R in pol: o=o+val(s,[raised('a',L,q),raised('b',DM*R,Dq)])
        return o*np.exp(2j*e*(q@v)*th)*np.sin(th/2)**(2*a)
    h=.01; return f(0),(f(h)-f(-h))/(2*h),(-f(2*h)+16*f(h)-30*f(0)+16*f(-h)-f(-2*h))/(12*h*h)/2
def ww2(th,q,pol,pic='ww'):
    z=np.exp(.5j*th); Dq=DM*q; s=S({'a':z,'b':1/z,'0':'0','oo':'oo'},{'a':q,'b':Dq}); o=0
    for L,R in pol:
        W=[raised('a',L,q),raised('b',DM*R,Dq)]
        if pic=='ww': W=[rw('oo')]+W+[rw('0')]
        o=o+val(s,W)
    return o*np.sin(th/2)**(2*(q[:4]@q[:4]).real)
def tint(th,q,pol,c1,c2,pic,n=40,X=6.):
    """1/2 int dt1 dt2 (connected): T=centre, t=difference (even, flat cut: drop 1/delta)"""
    # edges of scale pi-th: cluster T,t with sinh map at scale f
    f=min(np.pi-th,1.); um=np.arcsinh(40/f); x=np.linspace(-um,um,2*n+1); T=f*np.sinh(x); wT=f*np.cosh(x)*(x[1]-x[0])
    y=(np.arange(n)+.5)*um/n; t=f*np.sinh(y); wt=f*np.cosh(y)*um/n
    TT,tt=np.meshgrid(T,t,indexing='ij')
    g=lambda a,b: density(np.full(a.shape,th),a,b,q,pol,c1,c2,pic)
    D=.5*(g(TT+tt/2,TT-tt/2)+g(TT-tt/2,TT+tt/2))-unm(tt,c1,c2)*ww2(np.array([th]),q,pol,pic)[0]
    return np.einsum('ij,i,j->',D,wT,wt)      # t>0 doubled by 1/2*2 ; finite as t->0?
def rule(a,n=12,d0=.5):
    """nodes th, weights W so that sum W f = continued int_0^pi, f~th^(2a-2)(..) at D3, (pi-th)^-2 (1,y,y^2..) at D(-1)"""
    TH=[];W=[]
    x,_=roots_legendre(n); t=.5*(x+1); D=np.pi/2; d=d0*D; V=np.vander(t,n,increasing=True)
    for kind in 'ND':
        k=np.arange(n)
        if kind=='N': mom=d**(2*a-1)/(2*a-1+k)
        else: mom=np.array([-1.,np.log(d)]+[1/(j-1.) for j in range(2,n)])/d
        w=np.linalg.solve(V.T,mom)*(d*t)**(2-2*a if kind=='N' else 2); y=d*t
        x2,w2=roots_legendre(n); y=np.r_[y,.5*(D-d)*x2+.5*(D+d)]; w=np.r_[w,.5*(D-d)*w2]
        TH.append(y if kind=='N' else np.pi-y); W.append(w)
    return np.concatenate(TH),np.concatenate(W)
FP=-1/(4*np.pi)
def wwan(th,q,pol,c1,c2,x1=-.6,x2=-1.9):
    """closed chi integrals in the ww picture"""
    t1,t2=np.log(-x1),np.log(-x2); g=lambda a,b: density(th,np.full(th.shape,a),np.full(th.shape,b),q,pol,c1,c2,'ww')
    conn=.5*(g(t1,t2)+g(t2,t1))-unm(t1-t2,c1,c2)*ww2(th,q,pol)
    z=np.exp(1j*th); return .5*conn*abs(x1-z)**2*abs(x2-z)**2*(th/np.sin(th))**2/(x1*x2)

def coef(f,s,h=.01,m=8):
    """Taylor coefficients of f(y) y^s at a boundary"""
    y=h*np.arange(1,m+1); Y=np.asarray(f(y)).reshape(m,-1); return np.linalg.solve(np.vander(y,m,increasing=True),Y*(y**s)[:,None])
def c4(v): v=np.array(v); return " ".join(("%.4f"%x.real)+("%+.3fi"%x.imag if abs(x.imag)>1e-6 else "") for x in v)
def rich(v):
    """a->0 from a, a/2, a/4, .. (polynomial)"""
    v=list(v); k=1
    while len(v)>1: v=[(2**k*y-x)/(2**k-1) for x,y in zip(v[:-1],v[1:])]; k+=1
    return v[0]

# 1. Two zero-picture chi integrated along the D(-1) edge = displacing the D(-1)
q,l,pol,d,d2=kin(.37); chi=(d+d2)/np.sqrt(2)
A=tint(1.4,q,pol,chi,chi,'cc',50); B=disp(np.array([1.4]),q,pol,chi)[2][0]; C=tint(1.4,q,pol,chi,chi,'ww',50); E=wwan(np.array([1.4]),q,pol,chi,chi)[0]
assert abs(A-B)<1e-6*abs(B) and abs(C-E)<1e-6*abs(E)
print("1 chi chi integrated by brute force vs displaced brane: %.1e; w-raised picture vs closed form: %.1e"%(abs(A/B-1),abs(C/E-1)))

# 2. The same displaced density from separate code (the 2x2 engine of check_ledger.py), triplet included
with contextlib.redirect_stdout(io.StringIO()):
    src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'check_ledger.py')).read(); i=src.index('class Disc'); led={}
    import ast
    tree=ast.parse(src); keep=[]
    for n in tree.body:
        keep.append(n)
        if isinstance(n,ast.ClassDef) and n.name=='Disc': break
    exec(compile(ast.Module(keep,[]),'check_ledger','exec'),led)
class DD(led['Disc']):
    def mean(s,i,b): return led['Disc'].mean(s,i,b)+(b[4:]@s.v[4:])/s.ze[i]**2
v=.3*(d+.7*d2); th=np.array([.5,1.3,2.4]); z=np.exp(.5j*th); D=DD([z,1/z],[q,DM*q]); D.v=v
M=sum(D.corr([(0,L,q),(1,DM*R,DM*q)]) for L,R in pol); tr=np.trace(M,axis1=1,axis2=2)/2
s=S({'a':z,'b':1/z},{'a':q,'b':DM*q},v=v); o=sum(val(s,[raised('a',L,q),raised('b',DM*R,DM*q)]) for L,R in pol)
e1,e2=abs(tr/o-1).max(),abs(M-tr[:,None,None]*np.eye(2)).max(); assert e1<1e-10 and e2<1e-10
print("2 independent engine, displaced brane: mismatch %.1e, triplet %.1e"%(e1,e2))

# 3. The named operator (l_par.psi)(q_perp.psi): 1/theta coefficient at the D3 edge, over 2a
r=[]
for a in (.1,.01,.001):
    q,l,pol,d,d2=kin(a,3); chi=(d+d2)/np.sqrt(2); w=[]
    for f in (lambda t:disp(t,q,pol,chi)[1],lambda t:disp(t,q,pol,chi)[2],lambda t:wwan(t,q,pol,chi,chi)): w.append(abs(coef(f,2-2*a)[1][0])/2/a)
    r.append(w)
r=np.array(r); assert r[:,1:].max()<1e-3 and abs(r[1:,0]/r[:-1,0]-10**-.5).max()<.06
print("3 D3-edge 1/theta coefficient/(2a), a=.1,.01,.001: one chi",np.round(r[:,0],4),"(~sqrt a), two chi",['%.0e'%x for x in r[:,1:].max(1)])

# 4. The full W2chi2 disc
print("4 W2chi2, a=.1,.05,.025,.0125 then a->0; units of the unmarked disc (sign flipped: +1/2 means weight -1/2)")
for ref,names in (('tangent',('par','perp','mix')),('normal',('par','mix'))):
    for nm in names:
        cc=[];ww=[];hi=[]
        for a in (.1,.05,.025,.0125):
            q,l,pol,d,d2=kin(a,3,ref); th,W=rule(a,14); chi={'par':d,'perp':d2,'mix':.6*d+.8*d2}[nm]
            cc.append(2*FP*(W@disp(th,q,pol,chi)[2])); ww.append(2*FP*(W@wwan(th,q,pol,chi,chi)))
            m=-(chi@l)*(chi@q)                                                    # the map r -> r-(i/2) l exp(iq.r)
            assert abs(cc[-1]-ww[-1]-.5-m)<1e-5
        exp=.5+m; got=rich(cc); assert abs(got-exp)<5e-3 and abs(rich(ww))<5e-3
        print("  %-8s %-5s fixed position"%(ref,nm),c4(cc),'->',c4([got]),'expected',c4([exp]),'| fixed chi ->',c4([rich(ww)]))
# orders v^3, v^4 of the displaced disc: one wave on W2chi4
o3=[];o4=[]
for a in (.1,.05,.025,.0125):
    q,l,pol,d,d2=kin(a,3); th,W=rule(a,14); chi=.6*d+.8*d2; z=np.exp(.5j*th); N=12; w=np.exp(2j*np.pi*np.arange(N)/N); F=[]
    for x in .5*w:
        s=S({'a':z,'b':1/z},{'a':q,'b':DM*q},v=x*chi); F.append(FP*(W@(sum(val(s,[raised('a',L,q),raised('b',DM*R,DM*q)]) for L,R in pol)*np.exp(2j*x*(q@chi)*th)*np.sin(th/2)**(2*a))))
    F=np.array(F); o3.append(abs((F*w**-3).mean()/.5**3)); o4.append((F*w**-4).mean().real/.5**4)
assert abs(rich(o4))<5e-3 and o3[-1]/o3[0]<.4
print("  W2chi4, displaced brane: order 4",np.round(o4,4),'->',np.round(rich(o4),4),' order 3 (odd)',np.round(o3,3))

# ---- W4F ----
import long_w2chi2_wave as F4
W4=F4.W4; g=F4.Geo(.45); q,l,pol,k,ep=F4.kin2(.3,beta=.4); u=np.array([.31*g.K+.42j*g.Kp,.7*g.K+.2j*g.Kp]); x0=.45*g.K; h=1e-3
dx=lambda f:(8*(f(h)-f(-h))-(f(2*h)-f(-2*h)))/(12*h)
# 5. no photon: the W4 engine; eps->k: total x0-derivative; l->q: total derivative
A=W4.density(g,u,q,[(np.sqrt(w)*L,np.sqrt(w)*R) for w,L,R in pol])[0]; B=F4.density(g,u,q,pol); i=np.argmax(abs(B[0])); 
A=np.asarray(A).reshape(len(u),-1); B=B.reshape(len(u),-1); e0=abs(np.sort(abs(A),1)-np.sort(abs(B),1)).max()/abs(B).max()
X=F4.density(g,u,q,pol,x0,k,k); Y=dx(lambda t:F4.density(g,u,q,pol,x0+t,k,None)); c=np.vdot(Y,X)/np.vdot(Y,Y); e1=abs(X-c*Y).max()/abs(X).max()
R=np.r_[.3,-.2,.5,.1,.7,.4,-.6,.2,.1,.3].astype(complex); R=R-q*(R@l); f=lambda t:F4.density(g,u+t,q,[(1,None,R)],x0,k,ep)
Y=.5*(dx(f)-1j*dx(lambda t:f(1j*t))); X=F4.density(g,u,q,[(1,q,R)],x0,k,ep); c2=np.vdot(Y,X)/np.vdot(Y,Y); e2=abs(X-c2*Y).max()/abs(X).max()
assert e1<1e-7 and e2<1e-7
I=F4.waveint(F4.Geo(.3),*(lambda K:(K[0],K[2]))(F4.kin2(.1)),n=8)[0]; G=F4.Geo(.3); AA,UU=W4.density(G,np.array([.3*G.K+.2j*G.Kp]),F4.kin2(.1)[0],[(L,R) for _,L,R in F4.kin2(.1)[2]])
e3=abs(W4.project(I,UU)[0]+.7128572); assert e3<1e-4
print("5 W4F engine: photon eps->k total derivative %.0e, wave l->q total derivative %.0e, no photon: W4 contact at x=.3 off by %.0e"%(e1,e2,e3))
# 6. boundary coefficients with the photon present, F acting on the unraised w
print("6 W4F edges, F on w, over the unmarked disc; lambda=.3,.1,.03")
E3=[];E1=[];X1=[]
for la in (.3,.1,.03):
    a=.1*la*la; q,l,pol,k,ep=F4.kin2(a,beta=.15*la*la); g=F4.Geo(.3); x0=.5*g.K; U=F4.density(g,None,q,None,np.array([x0+0j]),k,ep,wave=False)[0]; m=abs(F4.proj(U)[2]).max()
    E3.append(max(abs(coef(lambda y:F4.density(g,b(y),q,pol,x0,k,ep),2-2*a,.0025)[1]).max()/2/a/abs(U).max() for b in (lambda y:.2*g.K+1j*y,lambda y:.3*g.K+1j*(g.Kp-y))))
    c=coef(lambda y:F4.density(g,g.K-y+.3j*g.Kp,q,pol,x0,k,ep),2,.005); E1.append([abs(F4.proj(c[j].reshape(U.shape)-(2*U if j==0 else 0))[2]).max()/m for j in (0,1)])
    e=F4.S.Dil(q,l); un=F4.S.sd(k,ep)                                            # xi1 vertex {w+,w,xi1,F,wave}: W2F density near a D(-1) point
    f=lambda y:(lambda z:F4.S.Nspin(z,np.conj(z),q,k,ep,e)*(abs(z)**4*np.sin((np.pi-y)/2)**(2*a)*abs((z-1)/(z+1))**(4*(k@q)))[:,None])(np.exp((.5+1j*(np.pi-y))/2))
    c=coef(f,2); X1.append([abs(c[0]/un+.5).max(),abs(c[1]/un).max()])
E1=np.array(E1);X1=np.array(X1); assert max(E3)<1e-4 and E1[2].max()<5e-3 and X1[2].max()<3e-3 and X1[2,1]<X1[0,1]/5 and E1[2,1]<E1[0,1]/5
print("  D3 edge, 1/theta over 2a:",['%.0e'%x for x in E3]); print("  D(-1) edge, 1/y^2 minus weight:",np.round(E1[:,0],4)," 1/y:",np.round(E1[:,1],4)); print("  xi1 vertex with a photon, 1/y^2 +1/2:",np.round(X1[:,0],5)," 1/y:",np.round(X1[:,1],5))
# 7. wave integrated over the disc at fixed x, x0: -1 plus the W2F photon rule
print("7 W4F wave integrated: (wave - rule)/unmarked")
for p,x in ((.3,.5),(.9,.5)):
    o=[F4.point(p,x,la,8) for la in (.2,.1)]; assert o[1]['As']<.02 and o[1]['As']<.5*o[0]['As'] and o[1]['S']<.02
    print("  x=%.1f x0/K=%.1f lambda=.2,.1: F on w"%(p,x),np.round([t['As'] for t in o],4),"(the photon rule itself: %.2f)"%o[1]['rule'],"sym x sym",np.round([t['S'] for t in o],4))
# 8. F on the raised w+: the misfit is one universal function times (q^eps)
o=[F4.point(.3,.5,.1,8,seed=s)['extra'] for s in (3,7)]; sp=abs(np.array(o)/np.mean(o)-1).max(); assert sp<.05
print("8 F on the raised w+: misfit/(q^eps)_sd at x=.3, two rays:",np.round(np.mean(o,1).real,2),"spread %.3f (not small; see report section 3)"%sp)
print("all assertions passed, %.0f s"%(time.time()-T0))
