"""Checks for ONE-SIDED.md.  Claude (Opus 5.6), 1 January 2027.  One process, about a minute.  NUMERICAL checks, not proofs.
Engines: check_axion_row.py (A) and, for the dilaton, the separate engine of check_why_fail.py as used by check_review_both_vertices.py.
New here: one side at a time, the reflected point pi-u, the open-leg exchange, finite (not only first-order) displacement, and the kappa^1 disc.
Densities are per du, in thesis S units, per unit displacement.  F = f + ih: f along the strip's width, h along its length."""
import os, sys, math, time
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'): os.environ[v]='1'
T0=time.time(); here=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,here); sys.dont_write_bytecode=True
import numpy as np, check_axion_row as A
from check_axion_row import *
wf1=A.wf; Lx,Rx=('C','L'),('C','R')
def ok(n,a,b,tol):
    a=complex(a); b=complex(b); print('[%4.0fs] %-84s %9.4f%+9.4fi | %9.4f%+9.4fi'%(time.time()-T0,n,a.real,a.imag,b.real,b.imag),flush=True); assert abs(a-b)<tol,(n,a,b)
NM=('R wall','kappa^1','Y','ten phi','sixteen theta')
# ---- entries, with a first-order (F=None) or finite displacement F of the raising changer
def finite(F):
    def w(z0,b1,b2,D):
        s=1 if z0.imag>0 else -1; rho=(z0-b1)/(z0-b2)*np.exp(1j*s*F); z=(b1-b2*rho)/(1-rho); q=(z-z0)/(z+z0); return q/(D-q)/F
    return w
def entries(u,kind,F=None):
    """[(value at displaced point) - (tight)]/F for the five entries"""
    A.wf=wf1 if F is None else finite(F); n=12 if F is None else 18; ct=1/math.tan(u); k=(lambda z:1/z) if F is None else (lambda z:1/(z-F))
    av=lambda B,nu:-np.mean([neck(u,kind,B,nu,P,k,N=n) for P in PP]); R=sum(2*ct*av('L',nu)+av('u',nu) for nu in (2,1))
    r=np.array([-2*r2*R,-A.kappa(u,kind),-A.Ywall(u,kind,N=8 if F is None else 11),-1j/r2*A.phitrace(u,kind,N=12 if F is None else 20),-1j/r2*A.thetatrace(u,kind,20)]); A.wf=wf1; return r
def thsides(u,kind,swap=False,N=20,moved=True):
    """theta entry for each side s of the one changer on the closed puncture.  swap: theta and propagator end exchange places (changer not moved)"""
    X=math.tan(u); ph=eN(N); V=pairs(kind,P0,L0,True); op=[]
    for i in range(16):
        va=SPP[i]+(-.5,0.,0.); vb=SPM[i]+(-1.5,0.,1.); op.append((bstrip(S(I16[i])),dc(R3(I16[i],pe(va,vb)[1]))))
    T=Tab([[xi_(),PC(q),a,c]+v for q in 'Fcb' for a,c in op for v in V]); x,o,jac=(0.,X,1.) if swap else (X,0.,1+X*X)     # theta has weight 1, the propagator end weight 0
    b=o+.4*min(abs(X),1)*ph[None,:]; a=.2*ph[:,None]
    return np.array([-1j/r2*(T.ev([ring(s,a),b,x,o,1j,-1j])*(-wf1(s*1j,X,0.,a) if moved else 1.)).mean()*jac for s in (1,-1)])
# ---- 1. reproduce, one side at a time, and fit
US=(.7,1.2,1.9); print('1. potential axion, first order, per f.  i x (...) = side-odd part')
for u in US:
    ct=1/math.tan(u); c2=ct*ct; E0=np.array([8*ct**3+4*ct,ct**3-3*ct,ct**3+ct,-10*ct**3-10*ct,8*ct],complex); odd=np.array([0,0,3+3*c2,0,-4-16*c2])
    for kind,s in ((Lx,1),(Rx,-1)):
        for v,sg in ((u,1),(pi-u,-1)):
            if sg<0 and s<0: continue
            e=entries(v,kind); d=abs(e-(sg*E0+1j*s*odd)); assert d.max()<.025,(u,kind,e)
            ok('u=%.3f side %s, sum of five; fit -+ i(1+13cot^2)'%(v,kind[1]),e.sum(),-1j*s*(1+13*c2),.02)
    assert abs(E0.sum())<1e-12
print('   entry fits hold: Y +-i 3csc^2, theta -+i(4+16cot^2), the other three have no side-odd part; real parts flip under u -> pi-u, imaginary parts do not')
print('   dilaton, one changer on the Ramond vertex (side s); only theta depends on the side')
ns={'__file__':os.path.join(here,'x.py')}; src=open(os.path.join(here,'check_review_both_vertices.py')).read(); i,j,k=[src.index(x) for x in ('# ---- 0. arithmetic','# ---- 1. weights','# Ramond wall: the neck')]
exec(src[:i]+src[j:k],ns); B={}
for fr in (0,1): B[fr]=ns['Theta'](3.,0,0,fr); B[fr].build()
def second(u,fr,y=1e-4,N=10):
    """the same theta entry from the other engine, with a real dilatino instead of a trace"""
    X=np.tan(u); ph=eN(N); T=B[fr]; o=[]; b=np.sqrt(min(abs(X),1)*y)*eN(16)[None,:]; a=.2*ph[:,None]
    for kd in 'NR': o.append([(T.W[kd].ev([ring(s,a),b,X,1j,-1j,1j*y,-1j*y],T.mom(y))*(-ns['one']('f',s*1j,a,X,0.))).mean() for s in (1,-1)])
    return -4*pi*np.mean(o,0)*(1+X*X)/(2j*pi)
for kind,fr in (('l',0),('D',1)):
    for u in US:
        ct=1/math.tan(u); od=16*ct*ct+fr*(2*ct*ct+8/3); a=thsides(u,kind); b=second(u,fr); r=thsides(pi-u,kind)
        ok('%s, u=%.1f, theta, side +, first engine'%({'l':'l vertex','D':'(A.27)'}[kind],u),a[0],16*ct-1j*od,4e-3); ok('   second engine, side +',b[0],16*ct-1j*od,4e-3)
        assert abs(a[1]-a[0].conjugate())<4e-3 and abs(b[1]-b[0].conjugate())<4e-3 and abs(r[0]-(-16*ct-1j*od))<4e-3
    for h in (1,-1): r=-2*r2*sum(-np.mean([2/math.tan(.7)*neck(.7,kind,'L',2,P,*w,hand=h)+neck(.7,kind,'u',2,P,*w,hand=h) for P in PP]) for w in ((lambda z:1/z,None),(lambda z:1+0*z,lambda z:1/z))); ok('   R wall at .7, side %+d: real'%h,r,-32.3836 if fr==0 else -36.5221,1e-3)
for u in US: d=thsides(u,'l',moved=False); ok('   no displacement, side + minus side -, l vertex, u=%.1f: 32i cot, odd'%u,d[0]-d[1],32j/math.tan(u),5e-3)
# ---- 2. axion theta entry from an amplitude with a dilatino, half by half (no trace over states)
print('2. axion theta entry from the amplitude <theta axion dilatino>, y -> 0')
p,k,lp,lk=kin(3.); lam=null(k)@np.array([1.,-.3,.5,.2,.7,-.4,.1,.6]); ST=np.array([lam,up(lp)@lo(p)@lam]).T
for half,sd in ((0,'L'),(1,'R')):
    AXs=AXC(p,lp,sd,1. if sd=='L' else -1.); D=DINO(U0(lam),half,GC[half](k,lam)); Ts=[Tab([[PC(q),xi_(),bstrip(S(I16[i]))]+a+[v0,v1] for q in 'Fcb' for a in AXs for v0,v1 in D]) for i in range(16)]; s=1 if sd=='L' else -1; y=1e-4
    for u in US[::2]:
        X=math.tan(u); c=1/X; a=.2*eN(16)[:,None]; b=math.sqrt(min(abs(X),1)*y)*eN(16)[None,:]; w=-wf1(s*1j,X,0.,a)*(1+X*X)
        v=np.array([(T.ev([b,ring(s,a),X,1j,-1j,1j*y,-1j*y],[(p,1j,-1j),(k,1j*y,-1j*y)])*w).mean() for T in Ts]); r=np.linalg.lstsq(ST,v,rcond=None)[0]; assert abs(ST@r-v).max()<1e-9
        ok('half %d side %s u=%.1f: trace part'%(half,sd,u),r.sum()/(2j*r2),8*c-1j*s*(4+16*c*c),5e-3)
# ---- 3. exchange of the two open legs
print('3. swap the two open legs, changer fixed: minus the value at pi-u')
for u in (.7,1.9):
    for kind in (Lx,'l'): ok('swapped theta entry, %s, u=%.1f'%('axion L' if kind==Lx else 'l vertex',u),thsides(u,kind,True)[0],-thsides(pi-u,kind)[0],1e-3)
# ---- 4. legal one-sided test: F(pi-u) = -F(u), also at finite F
print('4. one side only, finite F:  per F;  legal: F(pi-u) = -F(u)')
for u,kind,F in ((.7,Lx,.01),(1.2,Lx,.02),(1.9,Lx,.02),(1.9,Rx,.02),(1.2,Lx,.01+.01j)):
    a=entries(u,kind,F); b=entries(pi-u,kind,-F); print('      ',dict(zip(NM,np.round(a,3)))); m=abs(a).max()
    ok('u=%.1f side %s F=%s: legal sum'%(u,kind[1],F),a.sum()-b.sum(),0,3e-3)
    if np.isreal(F): ok('   at u alone: real part still zero',a.sum().real,0,3e-3)
    assert abs(a.sum())>2
# ---- 5. a shift h along the strip's length: the side average does NOT protect it
g=[entries(1.2,kd).sum() for kd in (Lx,Rx)]; c2=1/math.tan(1.2)**2       # R moves by +f-ih in its own orientation
ok('5. side average of the sum for a shift h along the length, per h: 1+13cot^2, even in u',(g[0]*1j+g[1]*(-1j))/2,1+13*c2,.01)
# ---- 6. kappa^1 disc
kd=lambda kind,P:Tab([[PC(q),[(1.,vec(q=-2,x=1,g=2),XI,None)]]+v for q in 'Fcb' for v in pairs(kind,P0,L0)]).ev([P,0.,1j,-1j],[(P0,1j,-1j)]).mean()
for kind in ('D','l'):
    for s in (1,-1): ok('6. <dilaton %s, kappa^1>, changer on side %+d'%(kind,s),kd(kind,ring(s,.2*eN(12))),-s*2*r2,1e-6)
for kind,s in ((Lx,1),(Rx,-1)):
    ok('   <axion %s, kappa^1>, tight changer'%kind[1],kd(kind,ring(s,.2*eN(12))),0,1e-6); q=lambda F:kd(kind,np.array([s*1j*np.exp(1j*s*F)]))/F; ok('   per F, changer displaced',(q(1e-3)+q(-1e-3))/2,2j*r2,1e-4)
print('all checks passed in %.0f s'%(time.time()-T0))
