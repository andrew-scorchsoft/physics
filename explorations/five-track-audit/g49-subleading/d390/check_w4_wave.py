"""One real soft dilaton on the W^4 disc: checks for W4-WAVE.md.  Run: python3 check_w4_wave.py  (under a minute)

alpha'=2, h=0.  Rectangle u in [0,K]x[0,K'], z=x sn^2 u: w+ at 0 and K+iK' (both raised), w at K and iK'.
Horizontal edges D3, vertical edges D(-1).  p=(pi/2K)^2; the unmarked singlet integrand is uniform in p on (0,1).
Wave e=eta-q l-l q, q^2=l^2=0, q.l=1, a=q_par^2.  Mark D=y d/dy is -(1/4 pi) int d^2u.  No fits: every removed term is a
power or log of a cut with an exponent known in advance (1/delta, log delta; theta^(2a-2) continued in a).
"""
import time
import numpy as np
from scipy.integrate import quad
from scipy.special import ellipe, ellipk, ellipkm1, roots_legendre
np.seterr(all='ignore'); T0=time.time(); FP=-1/(4*np.pi)
def say(*s): print(*s,' [%.0f s]'%(time.time()-T0),flush=True)
# ---------- spinors
sg=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1,-1]).astype(complex)]
O=np.zeros((2,2));I2=np.eye(2)
Gam=[np.block([[O,-1j*s],[1j*s,O]]) for s in sg]+[np.block([[O,I2],[I2,O]]).astype(complex)]
for m in range(4):
    for n in range(4): assert abs(Gam[m]@Gam[n]+Gam[n]@Gam[m]-2*(m==n)*np.eye(4)).max()<1e-14
C4=Gam[1]@Gam[3]
CC=C4; assert len({1 if abs(G.T@CC-CC@G).max()<1e-12 else -1 if abs(G.T@CC+CC@G).max()<1e-12 else 0 for G in Gam}-{0})==1
def slash(v): return sum(v[i]*Gam[i] for i in range(4))
def tgen(a,b): A,B=slash(a),slash(b); return .25*(A@B-B@A)       # psi_a psi_b -> (1/2)Gamma^{ab}
# dotted spinors = lower two components
# ---------- geometry
class Geo:
    def __init__(s,p):                                            # p=(pi/2K)^2
        K=np.pi/2/np.sqrt(p); s.K=K
        # solve K(m)=K ; m1=1-m
        lo,hi=-700.,0.                                            # log m1
        f=lambda l: ellipkm1(np.exp(l))
        for _ in range(200):
            mid=.5*(lo+hi)
            if f(mid)>K: lo=mid
            else: hi=mid
        s.m1=np.exp(.5*(lo+hi)); s.m=1-s.m1; s.Kp=ellipk(s.m1)
        s.tau=1j*s.Kp/K; s.alt=K>s.Kp
        s.c3=K+1j*s.Kp
    def zP(s,u):
        """zeta-hat=(ln theta1)' and P=-(ln theta1)'' """
        if not s.alt: f=np.pi/2/s.K; t=s.tau; z0=0;p0=0
        else: f=-1j*np.pi/2/s.Kp; t=-1/s.tau; z0=-np.pi*u/(2*s.K*s.Kp); p0=np.pi/(2*s.K*s.Kp)
        w=f*u; Z=0;P=0
        for n in range(-5,6):
            a=w+n*np.pi*t
            e=np.exp(2j*np.where(a.imag>0,a,-a)); sgn=np.where(a.imag>0,1,-1)
            Z=Z+sgn*1j*(e+1)/(e-1); P=P-4*e/(1-e)**2
        return f*Z+z0, f*f*P+p0
    def lnabs(s,u):
        """ln|theta1|^2 up to a constant"""
        if not s.alt: f=np.pi/2/s.K; t=s.tau; q0=0
        else: f=-1j*np.pi/2/s.Kp; t=-1/s.tau; q0=2*np.real(-np.pi*u**2/(4*s.K*s.Kp))
        w=f*u; r=0
        for n in range(-5,6):
            a=w+n*np.pi*t; im=np.abs(a.imag)
            e=np.exp(2j*np.where(a.imag>0,a,-a)); r=r+2*im+2*np.log(np.abs(1-e))
        return r+q0
    def scd(s,u):
        """sn,cn,dn by theta products in the convergent nome"""
        if not s.alt: return jac(u,s.K,s.Kp,s.m,s.m1)
        S,C,D=jac(1j*u,s.Kp,s.K,s.m1,s.m)                         # sn(u|m)=-i sn(iu|m1)/cn(iu|m1)
        return -1j*S/C,1/C,D/C
def jac(u,K,Kp,m,m1):
    lq=-np.pi*Kp/K; w=np.pi*np.asarray(u,complex)/2/K
    def ce(k,sg,e):                                                # q^e cos(kw) or sin(kw), overflow-safe
        A=np.exp(lq*e+1j*k*w); B=np.exp(lq*e-1j*k*w); return .5*(A+B) if sg else (A-B)/2j
    T1=T2=0; T3=T4=1+0j; a2=0; a3=a4=1.
    for n in range(0,7):
        e=(n+.5)**2; c=np.exp(lq*(e-.25)); a2+=2*np.exp(lq*e)
        T1=T1+2*(-1)**n*ce(2*n+1,0,e); T2=T2+2*ce(2*n+1,1,e)
        if n: T3=T3+2*ce(2*n,1,n*n); T4=T4+2*(-1)**n*ce(2*n,1,n*n); a3+=2*np.exp(lq*n*n); a4+=2*(-1)**n*np.exp(lq*n*n)
    return a3/a2*T1/T4, a4/a2*T2/T4, a4/a3*T3/T4
# ---------- kinematics
DM=np.array([1.]*4+[-1.]*6)
def kin(a,seed=1,ref='normal',lam=.0):
    """q_par^2=a (real q_par), q_perp null-completing; e=eta-q l-l q as list of (L,R)."""
    rng=np.random.default_rng(seed); n=rng.normal(size=4); n/=np.sqrt(n@n); d=rng.normal(size=6); d/=np.sqrt(d@d)
    q=np.r_[np.sqrt(a)*n,1j*np.sqrt(a)*d].astype(complex)
    if ref=='normal':
        d2=rng.normal(size=6); d2-=d*(d2@d); d2/=np.sqrt(d2@d2); l=np.r_[np.zeros(4),d/1j+d2*1.0].astype(complex); l=l/(l@q)
    elif ref=='tangent':
        n2=rng.normal(size=4); n2-=n*(n2@n); n2/=np.sqrt(n2@n2); l=np.r_[n+1j*n2,np.zeros(6)]; l=l/(l@q)
    else:                                                          # generic null
        l=rng.normal(size=10)+1j*rng.normal(size=10); l[9]=0; l[9]=np.sqrt(-(l@l)+0j); l=l/(l@q)
    assert abs(q@q)<1e-12 and abs(l@l)<1e-9 and abs(l@q-1)<1e-12
    E=np.eye(10,dtype=complex)
    return q,l,[(E[i],E[i]) for i in range(10)]+[(-q,l),(-l,q)]
par=lambda v: np.r_[v[:4],np.zeros(6)]
# ---------- integrand
def density(g,u,q,pol,parts=False):
    """|dz/du|^2-included matter sum, shape (N,2,2,2,2): w1dag,w2,w3dag,w4 dotted labels, in units of unmarked tau-tau*spin."""
    u=np.asarray(u,complex); ub=np.conj(u); N=len(u)
    sn,cn,dn=g.scd(u); x=g.m; z=x*sn**2; zu=2*x*sn*cn*dn
    d0=zu/z; dx=zu/(-x*cn**2); d1=zu/(-dn**2)                       # zu/(z-x_i), i=0,x,1
    zb=np.conj(z); zub=np.conj(zu); b0,bx,b1=np.conj(d0),np.conj(dx),np.conj(d1)
    sm,_,_=g.scd(u-ub); sp_,_,_=g.scd(u+ub+0j); c2,c2b=cn**2,np.conj(cn**2); s2=sn**2   # z-zb by the addition formula, no cancellation
    zz=x*sm*sp_*np.where(abs(c2)<.5,g.m1+x*(c2+c2b-c2*c2b),1-x*s2*np.conj(s2))
    ps=(zu/zz)*(zub/zz); p1=zu/zz                                      # for JJ contraction
    Z1,P1=g.zP(u); Zb1,Pb1=np.conj(Z1),np.conj(P1)
    Zm,Pm=g.zP(u-ub); Zp,Pp=g.zP(u+ub); Z2,_=g.zP(2*u); Zb2=np.conj(Z2)
    Z3,P3=g.zP(u-g.c3); Zb3,Pb3=g.zP(ub-g.c3); Z3p,_=g.zP(u+g.c3); Zb3p,_=g.zP(ub+g.c3)
    P13=ellipe(g.m)/g.K-g.m1
    a=(q[:4]@q[:4])
    ex=np.exp(a.real*(g.lnabs(u-ub)-g.lnabs(2*u)))*np.exp(1j*a.imag*(g.lnabs(u-ub)-g.lnabs(2*u)))
    qp=q[:4]; qn=q[4:]
    m1=-2*(Z1+Zb1); m3=-(Z3+Zb3+Zb3p+Z3p)                          # tau means / q_par : zeta(c3-u)=-zeta(u-c3)
    mN,mD=(Zm-Zp-Z2),-(Zm+Zp-Z2); bN,bD=(-Zm-Zp-Zb2),-(-Zm+Zp-Zb2)
    xN,xD=Pm+Pp,-Pm+Pp
    t13=2*P13
    Dq=DM*q
    w1=[d0,dx,d1]; w1b=[b0,bx,b1]
    # spin correlators as tensors over  l1(4) l2(4) l3(4) l4(4) restricted: l1,l3 upper (Gamma^mu dotted), l2,l4 dotted
    Cq=CC
    Uu=CC[:2,:2]; Dd=CC[2:,2:]
    F0=np.einsum('ac,bd->abcd',Uu,Dd)                              # a=w1 slot(upper), b=w2 (lower), c=w3(upper), d=w4(lower)
    def cur(T,ds):                                                 # sum_i T_i/(z-x_i) F0 (N,2,2,2,2); T 4x4 block diag
        Tu,Tl=T[:2,:2],T[2:,2:]
        return (ds[0][:,None,None,None,None]*np.einsum('ea,ebcd->abcd',Tu,F0)+ds[1][:,None,None,None,None]*np.einsum('eb,aecd->abcd',Tl,F0)
               +ds[2][:,None,None,None,None]*np.einsum('ec,abed->abcd',Tu,F0))
    def cur2(T,V):                                                 # J_T(z)J_V(zb) Ward sum
        out=np.zeros((N,2,2,2,2),complex)
        sl=[('ea,ebcd->abcd',0),('eb,aecd->abcd',1),('ec,abed->abcd',0)]
        for i,(si,ci) in enumerate(sl):
            Ti=T[:2,:2] if ci==0 else T[2:,2:]
            A=np.einsum(si,Ti,F0) if True else 0
            for j,(sj,cj) in enumerate(sl):
                Vj=V[:2,:2] if cj==0 else V[2:,2:]
                if i==j:                                           # S(l) -> J_V first: S(V l) then S(T V l)
                    X=np.einsum(si,Ti@Vj,F0)
                else: X=np.einsum(sj,Vj,np.einsum(si,Ti,F0))
                out+=(w1[i]*w1b[j])[:,None,None,None,None]*X
        K=T@V-V@T; c=cur(K,w1b); out+=p1[:,None,None,None,None]*c
        return out
    def twopt(p,pp):                                               # <p.psi(z) pp.psi(zb)> * zu^{1/2}zub^{1/2}: matrix p^{a adot}
        # p.psi ~ bilinear: p-slash in upper-lower block
        X=slash(p)[:2,2:]; Y=slash(pp)[:2,2:]                      # index (upper, lower)
        ei=np.linalg.inv(Uu); di=np.linalg.inv(Dd)
        # vector as chi_a chit_b M^{ab}: fixed by covariance: M = ei^T X di (up to normalisation)
        X=ei.T@X@di; Y=ei.T@Y@di
        z0,zx,z1_=[v/np.abs(v) for v in (z,-x*cn**2,-dn**2)]; y0,yx,y1=np.conj(z0),np.conj(zx),np.conj(z1_)
        # left 4pt: a,b at z,zb ; c,d at 0,1 :  T=-(z-1)(zb-0) e_ac e_bd + (z-0)(zb-1) e_ad e_bc ; right (x,inf): (zb-x)e_ac e_bd-(z-x)e_ad e_bc
        A1,A2=-(z1_*y0),(z0*y1); B1,B2=yx,-zx
        r=0
        for L,l in ((A1,0),(A2,1)):
            for Rr,rr in ((B1,0),(B2,1)):
                # a->c? upper labels: w1=a', w3=c' ; lower: w2=b', w4=d'
                sL='ma,nc' if l==0 else 'mc,na'; sR='pb,sd' if rr==0 else 'pd,sb'
                T=np.einsum('mp,ns,%s,%s->abcd'%(sL,sR),X,Y,Uu,Uu,Dd,Dd)
                r=r+(L*Rr)[:,None,None,None,None]*T
        return r                       # times 1/(z-zb), applied outside
    # normalise twopt: at z->zb must be p.pp z(z-x)(z-1)/S3 F0
    nrm=getattr(density,'nrm',None)
    if nrm is None:
        ei=np.linalg.inv(Uu); di=np.linalg.inv(Dd); p=np.array([.3,.2,-.5,.7])
        X=ei.T@slash(p)[:2,2:]@di
        # T at coincident: z(z-1)(z-x)[-e_ac e_bd+e_ad e_bc][..][e_ac e_bd - e_ad e_bc] 
        t=0
        for c1,sL in ((-1,'ma,nc'),(1,'mc,na')):
            for c2,sR in ((1,'pb,sd'),(-1,'pd,sb')): t=t+c1*c2*np.einsum('mp,ns,%s,%s->abcd'%(sL,sR),X,X,Uu,Uu,Dd,Dd)
        k=np.argmax(abs(F0)); nrm=(t.ravel()[k]/F0.ravel()[k])/(p@p); assert abs(t-nrm*(p@p)*F0).max()<1e-12
        density.nrm=nrm
    mat=np.zeros((N,4,4,2,2,2,2),complex)                          # mu(tau1) nu(tau3) a b c d
    e_=lambda f: f[:,None,None]
    del1=np.eye(4)
    for L,R in pol:
        Lp,Ln,Rp,Rn=L[:4],L[4:],R[:4],R[4:]
        mL=(Lp@qp)*mN+(Ln@qn)*mD; mR=(Rp@qp)*bN+(Rn@qn)*bD
        LR=(Lp@Rp)*xN+(Ln@Rn)*xD
        # boson pieces as (N,4,4)
        qq=np.outer(qp,qp)
        b0_=t13*del1[None]+e_(m1*m3)*qq[None]
        # with dX(u) only / dXb only / both
        def one(mean,V,c1,c3):                                     # extra current V.J with contractions c1 to tau1, c3 to tau3
            return e_(mean)*b0_+e_(c1*m3)*np.outer(V,qp)[None]+e_(c3*m1)*np.outer(qp,V)[None]
        BL=one(mL,Lp,2*P1,2*P3); BR=one(mR,Rp,2*Pb1,2*Pb3)
        Both=e_(mL*mR+LR)*b0_ + e_(mR*2*P1*m3+mL*0)*np.outer(Lp,qp)[None]+e_(mR*2*P3*m1)*np.outer(qp,Lp)[None] \
             +e_(mL*2*Pb1*m3)*np.outer(Rp,qp)[None]+e_(mL*2*Pb3*m1)*np.outer(qp,Rp)[None] \
             +e_(4*P1*Pb3)*np.outer(Lp,Rp)[None]+e_(4*P3*Pb1)*np.outer(Rp,Lp)[None]
        # fermion pieces
        TL=tgen(qp,Lp); Rt=DM*R; TR=tgen(Dq[:4],Rt[:4])
        JL=cur(TL,w1); JR=cur(TR,w1b)
        JJ=cur2(TL,TR)
        A,B,Cc,D=qp,Lp,Dq[:4],Rt[:4]
        JJ=JJ+(ps*(-(A@Cc)*(B@D)+(A@D)*(B@Cc)))[:,None,None,None,None]*F0
        A,B,Cc,D=qn,Ln,Dq[4:],Rt[4:]
        JJ=JJ+(ps*(-(A@Cc)*(B@D)+(A@D)*(B@Cc)))[:,None,None,None,None]*F0
        for s1,pv,nv in ((1,qp,Ln),(-1,Lp,qn)):
            for s2,pw,nw in ((1,Dq[:4],Rt[4:]),(-1,Rt[:4],Dq[4:])):
                c=nv@nw
                if c: JJ=JJ-s1*s2*c*ps[:,None,None,None,None]*twopt(pv,pw)/density.nrm
        mat+=np.einsum('nmk,abcd->nmkabcd',Both,F0)+np.einsum('nmk,nabcd->nmkabcd',BL,JR)+np.einsum('nmk,nabcd->nmkabcd',BR,JL)+np.einsum('nmk,nabcd->nmkabcd',b0_,JJ)
    # contract with Gamma^mu on w1dag, w3dag dotted spinors
    Gul=np.array([G[:2,2:] for G in Gam])                          # upper from lower
    A=np.einsum('nmkabcd,mae,kcf->nebfd',mat,Gul,Gul)
    unm=t13*np.einsum('abcd,mae,mcf->ebfd',F0,Gul,Gul)
    return ex[:,None,None,None,None]*A, unm
# projections: singlet-singlet, triplet-triplet
def project(A,unm):
    Dd=CC[2:,2:]; di=np.linalg.inv(Dd)
    # e,f labels (1,3), b,d labels (2,4); antisym part proportional to Dd
    iu=np.einsum('ebfd,fe,db->',unm,di,di)
    ss=np.einsum('...ebfd,fe,db->...',A,di,di)/iu
    sy=(A+np.swapaxes(A,-4,-2)); sy=(sy+np.swapaxes(sy,-3,-1))/4     # commuting w: symmetric in both
    scale=abs(unm).max()
    return ss, sy/scale
def rightonly(g,u,q,R):
    """<tau tau  Rbar-current e^{iqX}> for the Ward test"""
    u=np.asarray(u,complex); ub=np.conj(u)
    sn,cn,dn=g.scd(u); x=g.m; zu=2*x*sn*cn*dn
    b=[np.conj(zu/(x*sn**2)),np.conj(zu/(-x*cn**2)),np.conj(zu/(-dn**2))]
    Z1,P1=g.zP(u); Zb1,Pb1=np.conj(Z1),np.conj(P1); Zm,Pm=g.zP(u-ub); Zp,Pp=g.zP(u+ub); Z2,_=g.zP(2*u); Zb2=np.conj(Z2)
    Z3,P3=g.zP(u-g.c3); Zb3,Pb3=g.zP(ub-g.c3); Z3p,_=g.zP(u+g.c3); Zb3p,_=g.zP(ub+g.c3)
    a=(q[:4]@q[:4]).real; ex=np.exp(a*(g.lnabs(u-ub)-g.lnabs(2*u))); qp=q[:4]; qn=q[4:]; Rp,Rn=R[:4],R[4:]
    m1=-2*(Z1+Zb1); m3=-(Z3+Zb3+Zb3p+Z3p); bN,bD=(-Zm-Zp-Zb2),-(-Zm+Zp-Zb2); t13=2*(g.m-1+ellipe(g.m)/g.K)
    mR=(Rp@qp)*bN+(Rn@qn)*bD; e_=lambda f:f[:,None,None]
    b0_=t13*np.eye(4)[None]+e_(m1*m3)*np.outer(qp,qp)[None]
    BR=e_(mR)*b0_+e_(2*Pb1*m3)*np.outer(Rp,qp)[None]+e_(2*Pb3*m1)*np.outer(qp,Rp)[None]
    F0=np.einsum('ac,bd->abcd',CC[:2,:2],CC[2:,2:]); T=tgen((DM*q)[:4],(DM*R)[:4]); Tu,Tl=T[:2,:2],T[2:,2:]
    c=lambda f:f[:,None,None,None,None]
    JR=c(b[0])*np.einsum('ea,ebcd->abcd',Tu,F0)+c(b[1])*np.einsum('eb,aecd->abcd',Tl,F0)+c(b[2])*np.einsum('ec,abed->abcd',Tu,F0)
    mat=np.einsum('nmk,abcd->nmkabcd',BR,F0)+np.einsum('nmk,nabcd->nmkabcd',b0_,JR)
    Gul=np.array([G[:2,2:] for G in Gam])
    return ex[:,None,None,None,None]*np.einsum('nmkabcd,mae,kcf->nebfd',mat,Gul,Gul)
def w2(th,q,pol):
    """One wave on {w+,w}: singlet density per dt dtheta, D3 at theta=0, D(-1) at pi, normal-ordered pole removed."""
    z=np.exp(1j*th); zb=np.conj(z); s=np.sqrt(z); sb=np.conj(s); a=(q[:4]@q[:4]).real; qp,qn=q[:4],q[4:]; Dq=DM*q
    RN=-np.log(abs(1/(2*s))**2)-np.log(abs((s-sb)/(2*s*(s+sb)))**2); RD=np.log(abs(z-zb)**2); ex=np.exp(-.5*a*(RN-RD))
    sN,sD=(z+zb)/(2*s*sb*(z-zb)),1/(z-zb)
    mN=-(1/(2*s))*(1/s-1/(s-sb)+1/(s+sb)); mD=-1/(z-zb); bN=-(1/(2*sb))*(1/sb+1/(s-sb)+1/(s+sb)); bD=1/(z-zb)
    xN=(z+zb)/(2*abs(z)*(z-zb)**2); xD=-1/(z-zb)**2; out=0
    c=lambda A,B:(A[:4]@B[:4])*sN+(A[4:]@B[4:])*sD
    for L,R in pol:
        mL=(L[:4]@qp)*mN+(L[4:]@qn)*mD; mR=(R[:4]@qp)*bN+(R[4:]@qn)*bD; Rt=DM*R
        out=out+mL*mR+(L[:4]@R[:4])*xN+(L[4:]@R[4:])*xD-c(q,Dq)*c(L,Rt)+c(q,Rt)*c(L,Dq)
    return ex*out
def gl(n,a,b):
    x,w=roots_legendre(n); return .5*(b-a)*x+.5*(a+b),.5*(b-a)*w
def prod_rule(n,d,kind,a):
    """weights W_j on GL nodes y_j in (0,d) so that sum W_j F(y_j)= continued int_0^d y^s F, F analytic; kind N: s=2a-2, kind D: s=-2 dropping 1/delta, log delta"""
    x,_=roots_legendre(n); t=.5*(x+1)                       # y=d t
    if kind=='N': mom=np.array([1/(2*a-1+k) for k in range(n)])*d**(2*a-1)
    else: mom=np.array([-1.,np.log(d)]+[1/(k-1.) for k in range(2,n)])/d
    V=np.vander(t,n,increasing=True)
    return d*t, np.linalg.solve(V.T,mom)
def contact(p,q,pol,a,n=10,nr=10,d0=.35):
    """(ss, sym) mark/unmarked at fixed cross-ratio; int d^2u, retained strip const dropped at rho=min half-side"""
    g=Geo(p); A,B=g.K/2,g.Kp/2; l=min(A,B); P=[];W=[]
    corners=[(0,0,1,1),(g.K,0,-1,1),(g.K,g.Kp,-1,-1),(0,g.Kp,1,-1)]
    s,ws=gl(nr,0,1); s2=s*s; ws=2*ws/s
    def edge(kind,D,f0):                                           # product rule next to the edge, Gauss beyond; returns nodes, weights for bare integrand
        y,w=prod_rule(n,f0*D,kind,a); w=w*(y**(2-2*a) if kind=='N' else y**2)
        y2,w2_=gl(n,f0*D,D); return np.r_[y,y2],np.r_[w,w2_]
    for x0,y0,sx,sy in corners:
        for kind in 'ND':
            ph,wp=edge(kind,np.pi/4,d0); rm=l/np.cos(ph)
            for j in range(len(ph)):
                phi=ph[j] if kind=='N' else np.pi/2-ph[j]
                rr=np.r_[s*rm[j],1e-3*l]
                P.append(x0+sx*rr*np.cos(phi)+1j*(y0+sy*rr*np.sin(phi)))
                W.append(np.r_[ws/2, -(ws/2).sum()+np.log(rm[j]/l)]*rr**2*wp[j])
    if A>B*(1+1e-12):
        y,wy=edge('N',B,d0); m=max(1,int(np.ceil((g.K-2*B)/(1.5*B)))); ed=np.linspace(B,g.K-B,m+1)
        for i in range(m):
            x,wx=gl(8,ed[i],ed[i+1]); X,Y=np.meshgrid(x,y,indexing='ij'); w=np.outer(wx,wy)
            P+= [(X+1j*Y).ravel(),(X+1j*(g.Kp-Y)).ravel()]; W+=[w.ravel(),w.ravel()]
    elif B>A*(1+1e-12):
        x,wx=edge('D',A,d0); m=max(1,int(np.ceil((g.Kp-2*A)/(1.5*A)))); ed=np.linspace(A,g.Kp-A,m+1)
        for i in range(m):
            y,wy=gl(8,ed[i],ed[i+1]); X,Y=np.meshgrid(x,y,indexing='ij'); w=np.outer(wx,wy)
            P+=[(X+1j*Y).ravel(),(g.K-X+1j*Y).ravel()]; W+=[w.ravel(),w.ravel()]
    P=np.concatenate(P);W=np.concatenate(W); I=0
    for k in range(0,len(P),4000):
        D,unm=density(g,P[k:k+4000],q,pol); I=I+np.einsum('n,nebfd->ebfd',W[k:k+4000],D)
    ss,sy=project(I,unm); return -ss/(4*np.pi),-sy/(4*np.pi)
def pieces(z,q,pol):
    """F (two-form density), g1_zb, g1_z on w+ w background; homogeneous degrees -2,-2 (with exponent of degree 0)"""
    z=np.asarray(z,complex); zb=np.conj(z); r=abs(z); th=np.angle(z); a=(q[:4]@q[:4]).real
    F=w2(th,q,pol)/r**2
    s=np.sqrt(z); sb=np.conj(s)
    RN=-np.log(abs(1/(2*s))**2)-np.log(abs((s-sb)/(2*s*(s+sb)))**2); RD=np.log(abs(z-zb)**2); ex=np.exp(-.5*a*(RN-RD))
    sN=(z+zb)/(2*r*(z-zb)); sD=1/(z-zb); tm=-(1/s+1/sb)
    mN=-(1/(2*s))*(1/s-1/(s-sb)+1/(s+sb)); mD=-1/(z-zb); bN=-(1/(2*sb))*(1/sb+1/(s-sb)+1/(s+sb)); bD=1/(z-zb)
    c=lambda A,B:(A[:4]@B[:4])*sN+(A[4:]@B[4:])*sD
    qp=q[:4]; Dq=DM*q; f=0; fp=0; w=0
    for L,R in pol:
        Rt=DM*R; mR=(R[:4]@qp)*bN+(R[4:]@q[4:])*bD; mL=(L[:4]@qp)*mN+(L[4:]@q[4:])*mD
        f=f+(L[:4]@R[:4])*.5/s/sb**3+tm*(L[:4]@qp)*mR/s+tm*(c(L,Dq)*(qp@R[:4])-c(L,Rt)*(qp@qp))/sb
        fp=fp+(L[:4]@R[:4])*.5/sb/s**3+tm*(R[:4]@qp)*mL/sb+tm*(-c(q,Rt)*(qp@L[:4])+c(L,Rt)*(qp@qp))/s
        w=w+c(L,Rt)
    return F,-.5*f*ex,+.5*fp*ex,w*ex
def G_(z,q,pol):
    F,A,B,_=pieces(z,q,pol); zb=np.conj(z); return F*(z+1)+A, -F*(zb+1)+B      # dzb, dz components
def leg_log(f,a,n=14,d0=.3):
    tot0=tot1=0
    for kind in 'ND':
        # int over theta from the edge to pi/2;  ln sin = ln y + ln(sin y/y)
        D=np.pi/2; d=d0*D; x,_=roots_legendre(n); t=.5*(x+1); k=np.arange(n); s=(2*a-2) if kind=='N' else -2.
        e=s+1+k
        if kind=='N': m0=d**e/e; m1=d**e*(np.log(d)/e-1/e**2)
        else:
            with np.errstate(all='ignore'): m0=np.where(e==0,np.log(d),d**e/np.where(e==0,1,e)); m1=np.where(e==0,.5*np.log(d)**2,d**e*(np.log(d)/np.where(e==0,1,e)-1/np.where(e==0,1,e)**2))
        V=np.vander(t,n,increasing=True); W0=np.linalg.solve(V.T,m0/d**k); W1=np.linalg.solve(V.T,m1/d**k); y=d*t
        F=f(y if kind=='N' else np.pi-y)*y**(-s)
        tot0+=(W0*F).sum(); tot1+=(W1*F).sum()+(W0*F*np.log(np.sin(y)/y)).sum()
        y,w=gl(n,d,D); F=f(y if kind=='N' else np.pi-y); tot0+=(w*F).sum(); tot1+=(w*F*np.log(np.sin(y))).sum()
    return -tot0/4/np.pi,-tot1/4/np.pi
def corner(g,c0,th,rho):
    """Point at strip angle th (D3 at 0) about corner c0 = w1+, w2, w3+, w4."""
    e=np.exp(.5j*th); return {0:rho*e,1:g.K-rho*np.conj(e),2:g.c3-rho*e,3:1j*g.Kp+rho*np.conj(e)}[c0]
def corner_density(g,c0,th,rho,q,pol):
    A,U=density(g,corner(g,c0,th,rho),q,pol); ss,tt=project(A,U); return ss*rho**2/4,abs(tt).max()*rho**2/4      # d^2u=rho^2 dt dth/4

# ---- 1. integrand: Ward identity (L -> q gives a total derivative), at generic momentum
for ref in ('normal','tangent'):
    q,l,pol=kin(.37,1,ref); g=Geo(.5); R=np.r_[.3,-.2,.5,.1,.7,.4,-.6,.2,.1,.3].astype(complex); R=R-q*(R@l)
    u0=np.array([.31*g.K+.42j*g.Kp,.7*g.K+.2j*g.Kp]); h=1e-4
    A=density(g,u0,q,[(q,R)])[0]; f=lambda v:rightonly(g,v,q,R)
    d=.5*((f(u0+h)-f(u0-h))-1j*(f(u0+1j*h)-f(u0-1j*h)))/(2*h); k=np.vdot(d,A)/np.vdot(d,d)
    assert abs(A-k*d).max()/abs(A).max()<1e-5 and abs(abs(k)-1)<1e-5,(k,abs(A-k*d).max())
say('1. Ward identity of the five-point integrand holds (two references)')

# ---- 2. every leg: density factorises on the unmarked disc; raised legs carry an extra total derivative
th=np.array([.5,1.1,1.9,2.6])
for p in (.4,.15):
    g=Geo(p); rho=1e-3*min(g.K,g.Kp)
    for ref in ('normal','tangent'):
        q,l,pol=kin(.37,3,ref); ref2=w2(th,q,pol)
        for c0 in (1,3):
            s,t=corner_density(g,c0,th,rho,q,pol); assert abs(s/ref2-1).max()<1e-4 and t<1e-4
        D=[corner_density(g,c0,th,rho,q,pol)[0]-ref2 for c0 in (0,2)]; assert abs(D[0]-D[1]).max()<1e-4*abs(D[0]).max()
        q,l,pol=kin(1e-3,3,ref); x=(q[:4]@l[:4]).real; D=corner_density(g,0,th,rho,q,pol)[0]-w2(th,q,pol)
        assert abs(D-(4-2*x)/4*np.cos(th)).max()<.03
say('2. leg densities: unraised = W^2 density x unmarked; raised adds (T_par/4) cos(theta) as q->0')

# ---- 3. flat seam: a_w=0.  Curved seam ln(sin): a_w=(2+x)/8 on all four legs
g=Geo(.4); rho=1e-3*min(g.K,g.Kp)
for ref in ('normal','tangent'):
    o=[]
    for a in (.02,.01,.005):
        q,l,pol=kin(a,3,ref); x=(q[:4]@l[:4]).real
        o.append([leg_log(lambda t:w2(t,q,pol),a)]+[leg_log(lambda t,c=c0:corner_density(g,c,t,rho,q,pol)[0],a) for c0 in range(4)])
    o=np.array(o).real; ex=(o[0]-6*o[1]+8*o[2])/3                 # second-order extrapolation to a=0
    assert abs(ex[:,0]).max()<1e-3 and abs(ex[:,1]-(2+x)/8).max()<2e-3,ex
    print('   ',ref,'x=%.0f'%x,'flat:',np.round(ex[:,0],4),' curved:',np.round(ex[:,1],4),' claim',(2+x)/8)
say('3. flat rule is a_w=0; symmetric curved seam gives the same a_w on raised and unraised legs')

# ---- 4. raised leg with l'!=l: the cos u term and its vertical segment  (B=(T/4) sin, D=dB)
for lp in (1.,3.):
    S=lambda t:np.log(np.sin(t))+lp*(1-np.cos(t))/2; dS=lambda t:1/np.tan(t)+lp*np.sin(t)/2
    hor=FP*quad(lambda t:np.cos(t)*S(t),0,np.pi)[0]; ver=FP*quad(lambda t:np.sin(t)*dS(t),0,np.pi)[0]
    assert abs(hor-lp/16)<1e-8 and abs(hor+ver)<1e-8                 # times T_par/4
say("4. l'!=l: horizontal part (T_par/64) ln(l'/l), cancelled by the vertical segment")

# ---- 5. xi^1 vertex {w+,w,xi1,wave}
n=24; f,wf=gl(n,0,np.pi/2); s,ws=gl(n,0,1); e=np.arange(1,8)*.02; V=np.linalg.inv(np.vander(e/.02,7,increasing=True))
for ref in ('normal','tangent'):
    q,l,pol=kin(.05,3,ref); z=np.array([.6+.8j,-.7+.5j,1.9+.3j]); h=1e-5
    dx=[(G_(z+h,q,pol)[i]-G_(z-h,q,pol)[i])/(2*h) for i in (0,1)]; dy=[(G_(z+1j*h,q,pol)[i]-G_(z-1j*h,q,pol)[i])/(2*h) for i in (0,1)]
    assert abs(.5*(dx[0]-1j*dy[0])-.5*(dx[1]+1j*dy[1])).max()<1e-6*abs(dx[0]).max()                                        # closed
    zz=1e-4*np.exp(1j*th); A,B=G_(zz,q,pol); assert abs(-(A*np.exp(-1j*th)+B*np.exp(1j*th))*1e-8/pieces(np.exp(1j*th),q,pol)[3]-1).max()<1e-3   # w+ wall
    for r in (.5,1.7):                                               # no constant on the D(-1) edge at finite q
        zz=r*np.exp(1j*(np.pi-e)); A,B=G_(zz,q,pol); c=V@((A*np.exp(-1j*(np.pi-e))+B*np.exp(1j*(np.pi-e)))*e**2); assert abs(c[2]/4e-4)<1e-4 and abs(c[1]/.02)>1e-2
    o=[]
    for a in (.1,.05,.025):
        q,l,pol=kin(a,3,ref); full=leg_log(lambda t:w2(t,q,pol),a)[0].real
        c=(w2(np.array([np.pi-1e-4]),q,pol)[0]*1e-8).real; hd=[]
        for R in (.1,.05):                                           # half disc about xi1 at z=-1, flat cut y>delta: c*(-pi)+regular
            t=-np.pi*c
            for sgn in (1,-1):
                for i in range(n):
                    z=-1+R*s[i]*np.exp(1j*(np.pi/2-sgn*(np.pi/2-f))); t+=(ws[i]*wf*R*R*s[i]*(w2(np.angle(z),q,pol)/abs(z)**2-c/z.imag**2)).sum().real
            hd.append(-FP*t)
        o.append((full,2*hd[1]-hd[0]))
    o=np.array(o); lim=(o[0]-6*o[1]+8*o[2])/3
    assert abs(lim[0])<2e-3 and abs(lim[1]+.5)<2e-3; print('   ',ref,'full disc A(q):',np.round(o[:,0],4),'->',round(lim[0],4),'  xi1 leg:',np.round(lim[1],4))
# {xi1,xi1,wave}: pure D(-1) strip, density (tr e/4)/sin^2, tr e=8 at every q -> no finite part with a flat seam
assert all(abs(sum(L@R for L,R in kin(a,3,r)[2])-8)<1e-9 for a in (.3,.01) for r in ('normal','tangent','gen'))
T=2*(lim[0]+lim[1])-(1-2*.5); assert abs(T+1)<5e-3
say('5. xi1 exchange: 2 j/J - kappa = %.4f (expected y-weight -1)'%T)

# ---- 5b. the only place a 1/q could come from: coefficient of 1/theta at the D3 edge, over 2a
for ref in ('normal','tangent'):
    for a in (.1,.01):
        q,l,pol=kin(a,3,ref); g=Geo(.5); k=np.arange(1,8.); y=.005*g.Kp*k; V=np.linalg.inv(np.vander(k,7,increasing=True))
        for base,sgn in ((0,1),(1j*g.Kp,-1)):
            ss,tt=project(*density(g,.37*g.K+base+1j*sgn*y,q,pol)); w=y**(2-2*a)
            assert abs(V[1]@(w*ss))/.005/2/a<2e-5 and abs(np.einsum('k,kabcd->abcd',V[1]*w,tt)).max()/.005/2/a<2e-5
say('5b. no 1/theta term at the D3 edges, so no O(q) x 1/q')

# ---- 6. the five-point integral itself
def total(q,pol,a,nv=7):
    S=0;T=0
    for lo,hi in ((.006,min(.3,3*a)),(min(.3,3*a),1)):
        for v,w in zip(*gl(nv,lo,hi)):
            A,B=contact(v*v,q,pol,a,n=7,nr=7); S+=2*v*w*A; T=T+2*v*w*B
    return S.real,T
r=[contact(.3,*kin(.05,3,ref)[::2],.05,n=9,nr=9)[0] for ref in ('normal','tangent','gen')]; assert np.ptp(np.real(r))<2e-5
As=(.1,.05,.025); o=[total(*kin(a,3,'tangent')[::2],a) for a in As]
S=np.array([v[0] for v in o]); Tr=np.array([v[1] for v in o]); ex=lambda y:(y[0]-6*y[1]+8*y[2])/3
say('6. singlet',np.round(S,4),'->',round(ex(S),4),'; triplet max',[round(abs(t).max(),4) for t in Tr],'->',round(abs(ex(Tr)).max(),4))
assert abs(S-np.array([-.7160,-.8360,-.9106])).max()<3e-3 and abs(ex(S)+1)<1.5e-2 and abs(ex(Tr)).max()<1e-2
say('all checks pass')
