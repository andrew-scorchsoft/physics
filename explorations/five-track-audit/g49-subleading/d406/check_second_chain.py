"""A.27 second-representative finite-stub chain, D404 S units.

Checks use actual finite-q2 plumbing maps and the D404 rational residues,
extended to all even spin structures and to both Schiffer tangents.
No use of a full amplitude sum. Projection is Laurent, not exceptional BV.
"""
import pathlib, importlib.util
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

pi=np.pi
HERE=pathlib.Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('second',HERE.parent/'d404'/'check_second_vertex.py')
second=importlib.util.module_from_spec(spec); spec.loader.exec_module(second)

class Even(second.Elliptic):
    def __init__(self,t,nu):
        self.nu=nu
        super().__init__(t)
    def cs(self,w,d=0):
        if self.nu==2:return self.theta(2,w,d)
        ans=np.ones_like(w,dtype=complex) if d==0 else np.zeros_like(w,dtype=complex)
        return ans+2*sum((1 if self.nu==3 else (-1)**n)*self.q**(n*n)*n**d*np.cos(n*w+d*pi/2) for n in range(1,self.terms))
    def C(self,w):return self.cs(w)/self.cs(0.)
    def G(self,w):return self.cs(w,1)/self.cs(w)


def all_spin_residue_check():
    for nu in (2,3,4):
        e=Even(.73,nu); u=.82; r=.31+1j*pi*.73; h=.61
        for mode in ('D','strip'):
            a=second.analytic(e,u,r,h,mode); b=second.contour(e,u,r,h,mode,12)
            err=max(abs(a-b)); print('unreduced C.1 even spin',nu,mode,'error',err)
            assert err<1e-7



def central(y,Q,alpha,lam,shape=0.,Nangle=16):
    """Actual q2 neck section. Return two ground-subtracted components."""
    L=alpha*lam
    C=(.5-3/(8*L**2))*(4*L**2+1)/(4*L**2-1)
    b=np.exp(y); x=2*np.arctan(b); s=2*b/(1+b*b); c=(1-b*b)/(1+b*b)
    sigma=2*L*b; extra=(sigma-1)**2/sigma**3
    dextra=(sigma-1)*(3-sigma)/sigma**3
    f=(C+shape*extra)*c; df=-(C+shape*extra)*s*s+shape*dextra*c
    d0=1/(alpha*L*s); k0=d0*c-f/alpha
    d0y=-c*d0; k0y=-d0-df/alpha
    dp=d0+k0; dm=d0-k0
    dyplus=d0y+k0y; dyminus=d0y-k0y
    d=np.sqrt(Q)*d0; k=np.sqrt(Q)*k0
    R=1+d*d-k*k; D=np.sqrt(R*R-4*d*d)
    rho=2*d/(R+D); v=rho*rho
    Ty=(c*R-2*c*d*d-2*Q*k0*k0y)/D
    dTQ=-2*k0*k0/(D*(D+1-d*d+k*k))
    Ap=1-Q*dp*dp; Am=1-Q*dm*dm
    r=b*np.sqrt(Ap/Am); u=2*np.arctan(r)
    uy=np.sin(u)*(1-Q*dp*dyplus/Ap+Q*dm*dyminus/Am)
    uQ=np.sin(u)*(-dp*dp/Ap+dm*dm/Am)/2
    A=alpha*L/np.sqrt(Q); K=b+L*f; Dmap=1-b*L*f
    z=np.exp(2j*pi*(np.arange(Nangle)+.25)/Nangle)
    p=-1j*np.log((b[...,None]-r[...,None]+((Dmap+K*r)/A)[...,None]*z)/(b[...,None]+r[...,None]+((Dmap-K*r)/A)[...,None]*z))
    rhos=rho[...,None]; ue=u[...,None]
    def theta(j,w,der=0):
        return sum(((-1)**n if j==1 else 1)*rhos**(n*(n+1))*(n+.5)**der*(np.sin if j==1 else np.cos)((n+.5)*w+der*pi/2) for n in range(6))
    def F(w):return theta(1,w,1)/theta(1,w)
    def G(w):return theta(2,w,1)/theta(2,w)
    xm=p-ue; xp=p+ue
    RR=(theta(2,xm)*theta(1,xp)/(theta(2,xp)*theta(1,xm)))**2
    M=F(2*ue)+F(xm)-G(xp)
    G1=G(xp)-F(xp)+.5/np.tan(ue)
    G2=RR*(G(xm)+2*G(xp)-3*F(xm)+.5/np.tan(ue))
    P=16
    for n in range(1,7):P=P*((1+v**n)/(1-v**n))**8
    FT=P/8*np.mean(10*M+G1+G2,axis=-1).real
    FU=P/4*np.mean(RR,axis=-1).real
    deltaF=FT-12*c/s
    By=deltaF*c+FT*(Ty-c)+(FU-4)*s+FU*(uy-s)
    BQ=-deltaF/(2*Q)+FT*dTQ+FU*uQ
    return By,BQ


def central_compare(alpha,lam,shape=0.,n=32):
    y0=-np.log(2*alpha*lam)
    wall=2*quad(lambda y: central(y,1.,alpha,lam,shape)[0],y0,0,epsabs=2e-7,epsrel=1e-10)[0]
    ends=-2*quad(lambda q: central(y0,q,alpha,lam,shape)[1],0,1,epsabs=2e-7,epsrel=1e-9)[0]
    a,w=roots_legendre(n)
    Y=(a[:,None]+1)*(-y0)/2+y0; Q=(a[None,:]+1)/2
    # independent interior differentiation, fourth-order centered real FD
    ey=2e-5; eq=2e-4*Q
    def derivative_y():
        return (-central(Y+2*ey,Q,alpha,lam,shape)[1]+8*central(Y+ey,Q,alpha,lam,shape)[1]-8*central(Y-ey,Q,alpha,lam,shape)[1]+central(Y-2*ey,Q,alpha,lam,shape)[1])/(12*ey)
    def derivative_q():
        return (-central(Y,Q+2*eq,alpha,lam,shape)[0]+8*central(Y,Q+eq,alpha,lam,shape)[0]-8*central(Y,Q-eq,alpha,lam,shape)[0]+central(Y,Q-2*eq,alpha,lam,shape)[0])/(12*eq)
    dif=2*(-y0)/4*(w@(derivative_y()-derivative_q())@w)
    return wall,dif,ends


def central_test():
    for alpha,lam,shape in [(40,40,0.),(80,80,0.),(160,160,0.),(320,320,0.),(640,640,0.),(160,160,.8),(320,320,-.8),(320,320,2.),(320,2,0.)]:
        wall,interior,ends=central_compare(alpha,lam,shape,n=32)
        print(f'central A27 alpha={alpha:4}, lambda={lam:4}, shape={shape:+.2f}: wall {wall:.7f}, horizontal {interior:.7f}, ends {ends:.7f}, residual {wall+interior-ends:+.3g}')
        assert abs(wall+interior-ends)<.003
        if alpha==640 and shape==0:
            assert abs(wall-136)<.01 and abs(ends-210)<.02
        if alpha==320 and shape!=0:
            assert abs(wall-1.5*(272/3-4*shape/3-16*shape*shape/105))<.04 and abs(ends-210)<.03



def side_ns(q1,Q,alpha,lam):
    import mpmath as mp
    q1,Q,a,lam=map(mp.mpf,(q1,Q,alpha,lam)); L=a*lam
    b=q1/(2*L); x=2*mp.atan(b)
    d0=1/a; k0=1/(2*a); dp=d0+k0; dm=d0-k0
    d=mp.sqrt(Q)*d0; k=mp.sqrt(Q)*k0
    R=1+d*d-k*k; D=mp.sqrt(R**2-4*d*d); rho=2*d/(R+D); v=rho*rho
    Ap=1-Q*dp*dp; Am=1-Q*dm*dm
    r=b*mp.sqrt(Ap/Am); u=2*mp.atan(r); p=2*mp.atan(r/(mp.sqrt(3)*b)); p0=mp.pi/3
    dTQ=-2*k0*k0/(D*(D+1-d*d+k*k)); uQ=mp.sin(u)*(-dp*dp/Ap+dm*dm/Am)/2
    eta12=rho*mp.fprod((1-v**m)**12 for m in range(1,9))
    th=lambda nu,z,v=0:mp.jtheta(nu,z/2,rho,v)/2**v
    F=lambda z:th(1,z,1)/th(1,z)
    G=lambda nu,z:th(nu,z,1)/th(nu,z)
    E=lambda z:th(1,z)/th(1,0,1)
    # A.27 finite residues in any even spin structure, disc local germs.
    xm=p-u; xp=p+u
    def forms(nu):
        fac=th(nu,0)**4/eta12/8
        RR=(th(nu,xm)*E(xp)/(th(nu,xp)*E(xm)))**2
        m=F(2*u)+F(xm)-G(nu,xp)
        g1=G(nu,xp)-F(xp)+mp.cot(u)/2
        g2=RR*(G(nu,xm)+2*G(nu,xp)-3*F(xm)+mp.cot(u)/2)
        return fac*(10*m+g1+g2),fac*2*RR
    t4,u4=forms(4); t3,u3=forms(3)
    FT=t4-t3; FU=u4-u3
    xm0=p0-x; xp0=p0+x
    fm=mp.cot(xm0/2)/2; fp=mp.cot(xp0/2)/2
    RR0=(mp.sin(xp0/2)/mp.sin(xm0/2))**2
    dc=mp.cos(xm0)-mp.cos(xp0)
    A0=10*(mp.cot(x)/2+fm)-fp+mp.cot(x)/2+RR0*(-3*fm+mp.cot(x)/2)
    A1=18*mp.sin(xp0)+RR0*(-2*mp.sin(xm0)-4*mp.sin(xp0)+4*dc*(-3*fm+mp.cot(x)/2))
    FT0=-2*A0-A1/4
    FU0=-4*RR0-2*RR0*dc
    BQ=-(FT-FT0)/(2*Q)+FT*dTQ+FU*uQ
    return BQ,FT,FU,FT0,FU0


def side_test():
    import mpmath as mp
    mp.mp.dps=45
    P,W=roots_legendre(32)
    for alpha in (20,80,160,320,640):
        val=0
        for Q,w in zip((P+1)/2,W/2):
            bq,*_=side_ns(1,Q,alpha,alpha)
            val+=mp.mpf(w)*bq
        print('actual A27 NS side wall, alpha',alpha,':',float(-2*val))
        if alpha==640:assert abs(2*float(val)-210)<.05
    # Independent test of literal massless expansion in both tangents.
    for q1 in (1.,.2,.01):
        _,ft,fu,ft0,fu0=side_ns(q1,'1e-15',80,80)
        print('massless side exp residual, q1=',q1,float(ft-ft0),float(fu-fu0))
        assert abs(ft-ft0)<1e-8 and abs(fu-fu0)<1e-8



def side_ramond(q1,Q,alpha,lam,N=24):
    import mpmath as mp
    q1,Q,a,lam=map(mp.mpf,(q1,Q,alpha,lam)); L=a*lam
    b=q1/(2*L); x=2*mp.atan(b)
    d0=1/a; k0=1/(2*a); dp=d0+k0; dm=d0-k0
    d=mp.sqrt(Q)*d0; k=mp.sqrt(Q)*k0
    R=1+d*d-k*k; D=mp.sqrt(R**2-4*d*d); rho=2*d/(R+D); v=rho*rho
    Ap=1-Q*dp*dp; Am=1-Q*dm*dm
    r=b*mp.sqrt(Ap/Am); u=2*mp.atan(r)
    dTQ=-2*k0*k0/(D*(D+1-d*d+k*k)); uQ=mp.sin(u)*(-dp*dp/Ap+dm*dm/Am)/2
    eta12=rho*mp.fprod((1-v**m)**12 for m in range(1,9))
    th=lambda nu,z,v=0:mp.jtheta(nu,z/2,rho,v)/2**v
    F=lambda z:th(1,z,1)/th(1,z)
    G=lambda z:th(2,z,1)/th(2,z)
    E=lambda z:th(1,z)/th(1,0,1)
    fac=th(2,0)**4/eta12/8
    A=2*a/mp.sqrt(Q); K=1; Dmap=3*b
    FT=mp.mpf(0); FU=mp.mpf(0)
    for j in range(N):
        z=mp.exp(2j*mp.pi*(mp.mpf(j)+mp.mpf('.25'))/N)
        p=-1j*mp.log((A*(b-r)+(Dmap+K*r)*z)/(A*(b+r)+(Dmap-K*r)*z))
        xm=p-u; xp=p+u
        RR=(th(2,xm)*E(xp)/(th(2,xp)*E(xm)))**2
        m=F(2*u)+F(xm)-G(xp)
        g1=G(xp)-F(xp)+mp.cot(u)/2
        g2=RR*(G(xm)+2*G(xp)-3*F(xm)+mp.cot(u)/2)
        FT+=fac*(10*m+g1+g2)/N; FU+=fac*2*RR/N
    FT=FT.real; FU=FU.real
    FT0=12*mp.cot(x); FU0=mp.mpf(4)
    BQ=-(FT-FT0)/(2*Q)+FT*dTQ+FU*uQ
    return BQ,FT,FU,FT0,FU0


def side_total(q1,Q,alpha,lam):
    import mpmath as mp
    n,nt,nu,nt0,nu0=side_ns(q1,Q,alpha,lam)
    r,rt,ru,rt0,ru0=side_ramond(q1,Q,alpha,lam)
    q1,Q,a,lam=map(mp.mpf,(q1,Q,alpha,lam)); L=a*lam
    b=q1/(2*L); x=2*mp.atan(b)
    d0=1/a;k0=1/(2*a)
    u=2*mp.atan(b*mp.sqrt((1-Q*(d0+k0)**2)/(1-Q*(d0-k0)**2)))
    # use y=log q1 (equal log beta up to constant) rather than q1
    By=(nu+ru)*mp.sin(u)-(nu0+ru0)*mp.sin(x)
    return n+r,By


def side_total_test():
    import mpmath as mp
    mp.mp.dps=45
    # Both spin-summed primitives are regular at q1=0. Include B_u explicitly.
    for q1 in (1.,.1,.001,1e-5):
        qb,yb=side_total(q1,.6,320,320)
        print('A27 side total',q1,float(qb),float(yb))
        assert abs(qb)<.1 and abs(yb)<1e-8
    # Independent exact q1->0 BQ value from cancellation of the common pole.
    # It equals the transverse finite sum because the A.27 residue's constant
    # (8/8)Pν(F-G) matches the transverse, while its 3/2 pole cancels by Jacobi.
    spec=importlib.util.spec_from_file_location('cutoff',HERE.parent/'d405'/'check_cutoff.py')
    cutoff=importlib.util.module_from_spec(spec); spec.loader.exec_module(cutoff)
    qb,yb=side_total(1e-5,.6,320,320)
    want=cutoff.side_limit(.6,320)
    print('side A27 q1=0 limit vs transverse',float(qb),float(want),float(qb-want))
    assert abs(qb-want)<1e-8



def side_tangent_test():
    """Actual q2=1 upper side tangent. A.27 B_u is nonzero, unlike transverse.
    Compare actual side R neck+NS cubic with a reference fixed regular PCO
    on adjoining annulus. Since the thesis does not specify its exact local
    chart, these are explicit separated control placements, not a global cell.
    """
    import mpmath as mp
    mp.mp.dps=38
    qnodes,weights=roots_legendre(16)
    for alpha in (40,80,320,640):
        a=mp.mpf(alpha); L=a*a; d=1/a;k=1/(2*a)
        R=1+d*d-k*k; D=mp.sqrt(R**2-4*d*d);rho=2*d/(R+D);v=rho*rho
        geom=mp.sqrt((1-(d+k)**2)/(1-(d-k)**2)); p0=2*mp.atan(geom/mp.sqrt(3))
        eta12=rho*mp.fprod((1-v**m)**12 for m in range(1,9))
        th=lambda nu,z:mp.jtheta(nu,z/2,rho)
        P={nu:th(nu,0)**4/eta12 for nu in (2,3,4)}
        def UU(nu,u,p):return P[nu]/4*(th(nu,p-u)*th(1,p+u)/(th(nu,p+u)*th(1,p-u)))**2
        signed=[mp.mpf(0),mp.mpf(0)]
        absbound=mp.mpf(0); side_integral=mp.mpf(0)
        for q1,w in zip((qnodes+1)/2,weights/2):
            q1=mp.mpf(q1); w=mp.mpf(w); b=q1/(2*L); r=b*geom; u=2*mp.atan(r); A=2*a
            ramond=mp.mpf(0)
            for j in range(16):
                z=mp.exp(2j*mp.pi*(mp.mpf(j)+mp.mpf('.25'))/16)
                p=-1j*mp.log((A*(b-r)+(3*b+r)*z)/(A*(b+r)+(3*b-r)*z))
                ramond+=UU(2,u,p)/16
            vals=[ramond.real,-UU(3,u,p0),UU(4,u,p0)]
            measure=2*w*mp.sin(u)/q1
            side_integral+=sum(vals)*measure
            for i,p in enumerate((mp.mpf('.6'),mp.mpf('1.1'))):
                ref=UU(2,u,p)-UU(3,u,p)+UU(4,u,p)
                signed[i]+=(sum(vals)-ref)*measure
            absbound+=sum(abs(v) for v in vals)*measure
        print('A27 q2=1 actual side raw B_u integral',alpha,float(side_integral),
              'transition vs p=.6,1.1',float(signed[0]),float(signed[1]),'absolute per-spin bound',float(absbound))
        assert absbound<3/alpha and max(abs(v) for v in signed)<3/alpha


if __name__=='__main__':
    all_spin_residue_check()
    central_test()
    side_test()
    side_total_test()
    side_tangent_test()
