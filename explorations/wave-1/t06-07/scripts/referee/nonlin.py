"""Second order in the tide: does the corrected horizon still avoid logarithms?
Mode: l=2 'slow' tide (relative power rho^1), electric hole, even part + optional odd part.
Fields are solved order by order in  a (tide, up to a^2), eps (coupling, up to 1), lam (near-horizon
expansion, up to lam^3), with every multipole L=0..4.  At each step the weak-form equations are
M0(L, exponent) u = -residual.  A logarithm is needed exactly when the residual is not in the range of M0.
Usage: nonlin.py [odd amplitude]   (0 = even tide only)"""
import sys, time, numpy as np
import ring
from ring import *
LMAX=3
def table():
    el=[(a,b,e,n) for e in range(2) for n in range(LMAX+1) for a in range(3) for b in range(2)]
    ix={k:i for i,k in enumerate(el)}
    T=[(i,j,ix[z]) for i,x in enumerate(el) for j,y in enumerate(el) for z in [tuple(p+q for p,q in zip(x,y))] if z in ix]
    return el,ix,T
EL,IX,T=table(); N0=6*(LMAX+1); T0=[t for t in T if t[2]<N0]
ring.IX=IX; ring.EL=EL
class R2(Ring):
    def __init__(s,eps): s.D=2*N0 if eps else N0; s.T=T if eps else T0
import lin
from shifts import frame
NODES=lin.NODES; X0,W0=lin.X0,lin.W0
def bg(F):
    x=F.x; s=np.sqrt(1-x*x); o=np.ones_like(x); z=0*x; one=[o,z,z]; s2=[s*s,2*s*x,2*(x*x-s*s)]
    for n in range(LMAX+1):
        F.add('g',0,0,2+n,one,-(-1.)**n*(n+1),(0,0,0,n)); F.add('A',0,None,1+n,one,(-1.)**n,(0,0,0,n))
    for n,c in enumerate([1.,2.,1.]):
        F.add('g',2,2,-2+n,one,c,(0,0,0,n)); F.add('g',3,3,n,one,c,(0,0,0,n)); F.add('g',1,1,n,s2,c,(0,0,0,n))
class Series:
    """u[(p,q)][n][L] = coefficients in basis idxs(L); p tide order, q coupling order"""
    def __init__(s): s.u={}
    def add(s,F,q):
        for (p,qq),U in s.u.items():
            if qq>q: continue
            for n,UL in U.items():
                for L,v in UL.items():
                    b=basis(L,F.x)
                    for c,j in zip(v,lin.idxs(L)):
                        if c!=0:
                            for (kd,a,cc,pw,Th) in b[j]: F.add(kd,a,cc,pw+p*G1+n,Th,c,(p,0,qq,n))
G1=1
def residual(ser,LS,p,q,n,want=None,op=True):
    """weak residual at order a^p eps^q lam^n, for all tests; want: combination dict for the correction term"""
    tests=[(L,k) for L in LS for k in range(len(lin.idxs(L)))]; m=len(tests); x=np.repeat(X0,m); I=np.tile(np.arange(m),NODES)
    def fill(eps,qmax):
        R=R2(eps); F=Fields(R,x,NODES*m)
        if eps:  # complex coupling-order fields
            for nm in ('g','dg','ddg','dA','ddA'): setattr(F,nm,getattr(F,nm).astype(complex))
        bg(F); ser.add(F,qmax)
        for i,(L,k) in enumerate(tests):
            for (kd,a,c,pw,Th) in basis(L,x)[lin.idxs(L)[k]]: F.add(kd,a,c,pw-1-p*G1-n,Th,1.0*(I==i),(0,1,0,0))
        return F
    def integ(v,key): return np.einsum('xj,x->j',v[IX[key]].reshape(NODES,m),W0)
    out=0
    if q==0: out=integ(ring.L0(fill(False,0)),(p,1,0,n))
    else:
        out=integ(ring.L0(fill(True,1)),(p,1,1,n))
        if op:
            o=ops(fill(False,0),list(want)); out=out+sum(c*integ(o[k],(p,1,0,n)) for k,c in want.items())
    r={}; i=0
    for L in LS: k=len(lin.idxs(L)); r[L]=out[i:i+k]*lin.norm(L); i+=k
    return r
def matrices(LS,gs):
    """linear operators from the already tested linear module (its own ring tables)"""
    return {(L,g):lin.M0(L,0.,g,0) for L in LS for g in gs}
def step(ser,LS,p,q,nmax,M,want=None,seed=None,log=None):
    U=ser.u.setdefault((p,q),{})
    for n in range(nmax+1):
        if seed is not None and n==0: U[0]=seed; continue
        r=residual(ser,LS,p,q,n,want); U[n]={}
        for L in LS:
            A=M[(L,p*G1+n)]; x=np.linalg.lstsq(A,-r[L],rcond=1e-9)[0]; bad=np.abs(A@x+r[L]).max(); x[abs(x)<1e-14]=0
            U[n][L]=x
            if log is not None and bad>1e-7*max(1,np.abs(r[L]).max()): log.append((p,q,n,L,float(bad)))
            if log is not None: log.append(('max',p,q,n,L,float(np.abs(r[L]).max()),float(bad)))
def mats(LS):
    st=ring._table(); ring.EL,ring.IX,ring.T=st; lin.IX=st[1]; M=matrices(LS,range(0,2+LMAX+1)); f=frame(2,0.,1); f3=frame(2,0.,3)
    ring.IX,ring.EL=IX,EL; return M,f,f3
COMB={'field redefinition R(F^2)^2':{'RF4':1.},'field redefinition E.FF F^2':{'ExF':1.},
      'on-shell Gauss-Bonnet (1/2)WW - 2 S Sbar':{'WW':.5,'SSb':-2.},
      'K':{'S2Sb':1.,'SWW':-.5,'FWWF':-1.},'K with S2Sb coefficient 1.01':{'S2Sb':1.01,'SWW':-.5,'FWWF':-1.}}
def run(odd=0.,comb=COMB,jitter=0.,rng=None):
    """jitter: add random multiples of the null vectors (gauge and free tides) at every step; must not change the first obstruction"""
    t=time.time(); LS=(0,1,2,3,4) if odd else (0,2,4); M,(NR,NL,B),(NR3,NL3,B3)=mats(LS)
    phys=NR@np.linalg.svd(B)[2][:2].T
    pick=lambda rows:phys@np.linalg.svd(phys[rows,:])[2][-1]
    ev=pick([5,7]); od=pick([0,1,2,3,4,6]); ev=ev/ev[4]; od=od/od[5]; ev[abs(ev)<1e-12]=0; od[abs(od)<1e-12]=0
    print('\ntide: even',ev.round(4),'+',odd,'* odd',od.round(4),'jitter',jitter)
    base=Series(); lg=[]; step(base,[2],1,0,LMAX,M,seed={2:ev+odd*od},log=lg); step(base,LS,2,0,LMAX,M,log=lg)
    def first(lg):
        bad=[x for x in lg if x[0]!='max']; ok=max([x[-1] for x in lg if x[0]=='max' and x[1:5] not in [b[:4] for b in bad]]+[0])
        if not bad: return 'no logarithm through (tide^2, eps^1, rho^%d); worst remainder %.1e'%(2+LMAX,ok)
        k=min((b[0],b[2]) for b in bad); b=[x for x in bad if (x[0],x[2])==k]
        return 'FIRST LOG at tide^%d rho^%d, multipole(s) %s, size %s; worst remainder before/elsewhere %.1e'%(k[0],k[0]+k[1],[x[3] for x in b],[round(x[4],4) for x in b],ok)
    print('Einstein-Maxwell:',first(lg)); out={}
    for nm,w in comb.items():
        s=Series(); s.u=dict(base.u); lg=[]
        step(s,[0],0,1,LMAX,M,w,log=lg); step(s,[2],1,1,LMAX,M,w,log=lg); 
        if jitter:   # random null vectors at coupling order, tide order 1
            for n in (0,1,2):
                N=np.linalg.svd(M[(2,1+n)])[2][-(4 if n in(0,2) else 2):]; s.u[(1,1)][n][2]=s.u[(1,1)][n][2]+jitter*rng.normal(size=len(N))@N
                if n<LMAX:   # re-solve the later orders consistently
                    U=s.u[(1,1)]
                    for k in [k for k in U if k>n]: del U[k]
                    for k in range(n+1,LMAX+1): U[k]={2:np.linalg.lstsq(M[(2,1+k)],-residual(s,[2],1,1,k,w)[2],rcond=1e-9)[0]}
        step(s,LS,2,1,LMAX,M,w,log=lg); print(nm+':',first(lg),round(time.time()-t),'s',flush=True)
        r=[x for x in lg if x[0]!='max']
        if r and r[0][:4]==(2,1,1,2):
            q=Series(); q.u={k:({n:v for n,v in U.items() if n<1} if k==(2,1) else U) for k,U in s.u.items()}
            rr=residual(q,[2],2,1,1,w)[2]; P=NL3.T@rr; c=-np.linalg.pinv(B3,rcond=1e-9)@P; v=NR3@c
            U3=np.linalg.svd(B3)[0]; print('   residual along gauge directions %.1e, along physical ones'%abs(U3[:,2:].T@P).max(),(U3[:,:2].T@P).round(5))
            print('   coefficient of rho^3 log rho P_2 (basis tt,rr,rtheta,trace,traceless,tphi,At,Aphi), up to gauge:',v.round(6)); out[nm]=v
            dx=lambda z,g:2*(g+1)*z[6]+z[0]-z[1]   # relative change of F^2 on the throat: gauge invariant there
            if not odd: print('   invariant form: F^2/F0^2 contains u rho P2 and then  %.10f  u^2 eps rho^3 log(rho) P2'%(dx(v.real,3)/dx(ev,1)**2))
    return out
COMB['family member n=3']={'S2WW':1.5,'SFWWF':6.,'S3Sb':-2.}
if __name__=='__main__':
    r={'K':COMB['K']}
    run(0.)
    run(0.,r,0.3,np.random.default_rng(3))
    run(0.6,{k:COMB[k] for k in list(COMB)[1:4]})
