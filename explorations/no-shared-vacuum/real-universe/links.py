"""Links and bounds on W(x,x) in an expanding, spatially flat universe. Units: Hubble time today = 1, a(today) = 1.
Near the light cone the interval between two points has volume (pi/24) s^2 A(1,2), where s is the flat interval in
(conformal time, comoving distance) and A = 6 * integral_0^1 l(1-l) a^4 dl along the light ray (derived in REPORT.md).
Rule 'plain': Delta = kappa on links. Rule 'mended': kappa*sqrt(A)/(a1 a2), whose average is the conformally coupled field.
J is defined so that sum over past links of (Delta/kappa)^2 = 2 pi sqrt(6 rho) J; in flat space J = T^2/2, so T_eff = sqrt(2J)."""
import numpy as np, sympy as sp
from scipy.stats import qmc
from scipy.interpolate import CubicSpline
from math import pi
S6=6**.5; K=1/(2*pi*S6)
Om=0.315; h=0.674; Or=4.18e-5/h**2; OL=1-Om-Or                 # Planck 2018 (1807.06209); radiation: CMB + 3 light neutrinos
gx,gw=np.polynomial.legendre.leggauss(24); gx=(gx+1)/2; gw=gw/2

class U:
    """a(eta) by table, eta from the start (0) to a_end"""
    def __init__(s,om,orr,ol,aend=1.,flat=False):
        s.flat=flat
        if flat: s.eta0=1.; s.a=lambda e:np.ones_like(e); s.t0=1.; return
        x=np.linspace(np.log(1e-9),np.log(aend),60001); a=np.exp(x); E=np.sqrt(orr*a**-4+om*a**-3+ol)
        f=1/(a*E); g=1/E; d=x[1]-x[0]
        e0=a[0]/np.sqrt(orr) if orr else 2*np.sqrt(a[0]/om)
        eta=e0+np.r_[0,np.cumsum((f[1:]+f[:-1])/2*d)]; t=np.r_[0,np.cumsum((g[1:]+g[:-1])/2*d)]
        s.sp=CubicSpline(np.sqrt(eta),a); s.etat=eta; s.tt=t; s.at=a
        s.a=lambda e:s.sp(np.sqrt(np.maximum(e,0))); s.eta0=eta[-1]; s.t0=t[-1]
    def A(s,e1,e2):
        if s.flat: return np.ones(np.broadcast(e1,e2).shape)
        e1,e2=np.broadcast_arrays(e1,e2); out=np.zeros(e1.shape)
        for l,w in zip(gx,gw): out+=6*w*l*(1-l)*s.a(e1+(e2-e1)*l)**4
        return out
    def amp(s,e1,e2,rule):        # (Delta/kappa) on a link
        return 1. if rule=='plain' else np.sqrt(s.A(e1,e2))/(s.a(e1)*s.a(e2))
    def J(s,e,lo,hi,rule,n=160):  # links of a point at e to points with conformal time lo..hi (one side)
        l,w=np.polynomial.legendre.leggauss(n); e=np.atleast_1d(e)[:,None]; y=lo+(hi-lo)*((l+1)/2); w=w/2*(hi-lo)
        r=abs(e-y); AA=np.maximum(s.A(e,y),1e-300)
        return (w*r*s.a(y)**4/np.sqrt(AA)*s.amp(e,y,rule)**2).sum(1)
    def g(s,e1,e2,rz,lo,hi,rule,n=24):   # number (weighted) of common partners of two points, at conformal times lo..hi
        l,w=np.polynomial.legendre.leggauss(n); out=np.zeros(np.shape(rz))
        for li,wi in zip((l+1)/2,w/2):
            t=lo+(hi-lo)*li; f=s.a(t)**4/np.sqrt(np.maximum(s.A(e1,t)*s.A(e2,t),1e-300))
            out+=wi*f*s.amp(e1,t,rule)*s.amp(e2,t,rule)
        return 3*pi/rz*out*np.maximum(hi-lo,0)

def bounds(u,rule,e1,e2,m=14,seed=1):
    """window e1..e2. Returns (M2, M4)/N with kappa=1: M2 = c2*sqrt(rho), M4 = c4*rho; then m >= .5 K M2^1.5/M4^.5"""
    q=qmc.Sobol(3,seed=seed).random_base2(m); L=e2-e1
    x,wx=np.polynomial.legendre.leggauss(64); x=e1+L*(x+1)/2; wx=wx/2*L*u.a(x)**4; N=wx.sum()
    n=lambda e:np.array([2*pi*S6*(u.J(v,e1,v,rule,96)[0]+u.J(v,v,e2,rule,96)[0]) for v in e])
    nt=n(x); M2=(wx*nt).sum()/N; re=2*(wx*nt**2).sum()/N
    # two below (x at ex, x' later by z, comoving distance rz), two above
    ex=e1+L*q[:,0]; z=(e2-ex)*q[:,1]; rm=2*(e2-ex)-z; rz=z+(rm-z)*q[:,2]; jac=L*(e2-ex)*(rm-z)
    gg=u.g(ex,ex+z,rz,ex+(rz+z)/2,np.full_like(ex,e2),rule)
    I=2*2*(jac*u.a(ex)**4*u.a(ex+z)**4*4*pi*rz**2*gg**2).mean()/N
    # x below y,y' below z
    z=(e2-ex)*q[:,1]; rz=z*q[:,2]; jac=L*(e2-ex)*z
    gg=u.g(ex,ex+z,rz,ex+(z-rz)/2,ex+(z+rz)/2,rule)
    II=4*(jac*u.a(ex)**4*u.a(ex+z)**4*4*pi*rz**2*gg**2).mean()/N
    return M2,re,I,II,.5*K*M2**1.5/(re+I+II)**.5,.5*K*M2**.5

def edge(u,rule,m=14):
    """SJ state of the web up to 'today' at a point on the last slice: lower and upper bound on mean W (moments of the spectral measure)"""
    e0=u.eta0; n0=2*pi*S6*u.J(e0,0,e0,rule)[0]; q=qmc.Sobol(2,seed=3).random_base2(m)
    y,w=np.polynomial.legendre.leggauss(96); y=e0*(y+1)/2; w=w/2*e0
    ny=np.array([2*pi*S6*(u.J(v,0,v,rule)[0]+u.J(v,v,e0,rule)[0]) for v in y])
    s=2*pi*S6*(w*(e0-y)*u.a(y)**4/np.sqrt(np.maximum(u.A(y,e0),1e-300))*u.amp(y,np.full_like(y,e0),rule)**2*ny).sum()
    z=e0*q[:,0]; ez=e0-z                      # z = how much earlier the other point is
    rm=2*e0-z; rz=z+(rm-z)*q[:,1]             # unrelated: common past partners at eta < e0-(rz+z)/2
    gg=u.g(np.full_like(z,e0),ez,rz,np.zeros_like(z),e0-(rz+z)/2,rule); I=(e0*(rm-z)*u.a(ez)**4*4*pi*rz**2*gg**2).mean()
    rz=z*q[:,1]; gg=u.g(ez,np.full_like(z,e0),rz,ez+(z-rz)/2,ez+(z+rz)/2,rule); II=(e0*z*u.a(ez)**4*4*pi*rz**2*gg**2).mean()
    return n0,.5*K*n0**1.5/(n0**2+s+I+II)**.5,.5*K*n0**.5

if __name__=="__main__":
    # 0. does the averaged link rule give the conformally coupled field? ratio = a1 a2/sqrt(A). Compare with 1701.07212 eq (64)
    H,H2,L,l=sp.symbols('H Hp L l'); a=1+H*l+(H2+H**2)*l**2/2   # a(eta), a(0)=1, H=a'/a, Hp=(a'/a)'
    A=6*sp.integrate(l*(1-l)*sp.series(a.subs(l,l*L)**4,L,0,3).removeO(),(l,0,1))
    r=sp.series(a.subs(l,L)/sp.sqrt(A),L,0,3).removeO(); print("ratio averaged link rule / true field =",sp.factor(sp.expand(r)),"; R_ab y^a y^b on a light ray = 2(H^2-Hp)L^2")
    F=U(0,0,0,flat=True); b=bounds(F,'plain',0,1); print("flat check, slab T=1: M2 %.3f (5.130) retraced %.2f (55.27) I %.1f (148.8) II %.1f (74.4)  -> %.4f T <= m <= %.4f T (0.0226, 0.0736)"%b)
    n0,lo,up=edge(F,'plain'); print("flat, SJ at the last slice: %.4f T <= W <= %.4f T; 'earlier' state %.4f T"%(lo,up,2*up))
    u=U(Om,Or,OL); print("\nOur universe: conformal age %.4f, age %.4f Hubble times"%(u.eta0,u.t0))
    for nm,v in [("radiation only",U(0,1,0)),("matter only",U(1,0,0)),("ours",u)]:
        for rule in ('plain','mended'):
            J=v.J(v.eta0,0,v.eta0,rule)[0]; print("%-15s %-7s past links: J=%.5f  T_eff/age = %.4f"%(nm,rule,J,(2*J)**.5/v.t0))
    print("analytic T_eff/age, plain: radiation sqrt(2/5)=%.4f  matter sqrt(9/28)... J/t^2 = 1/5 and 9/56"%(.4**.5))
    zz=[.1,.5,1,2,5,10,100,1100,3400]; print("\nWhere today's past links go: share of links reaching back beyond redshift z; ratio = averaged rule/true field")
    for z in zz:
        ez=np.interp(1/(1+z),u.at,u.etat); tz=np.interp(1/(1+z),u.at,u.tt)
        s=[u.J(u.eta0,0,ez,r)[0]/u.J(u.eta0,0,u.eta0,r)[0] for r in ('plain','mended')]
        print("z=%6g  age then %.5f of now  plain %.2e  mended %.2e   ratio %.4f"%(z,tz/u.t0,*s,1/u.amp(np.array([ez]),np.array([u.eta0]),'mended')[0]))
    print("\nBounds, W in units of (age)*l^-3. Any state, averaged over the 4-volume of the window; then SJ on the last slice")
    for nm,v in [("radiation",U(0,1,0)),("matter",U(1,0,0)),("ours",u)]:
        for rule in ('plain','mended'):
            for f in ((0,) if nm!="ours" else (0,.5,.9)):
                e1=np.interp(f*v.t0,v.tt,v.etat) if f else 1e-6*v.eta0
                b=bounds(v,rule,e1,v.eta0); print("%-9s %-7s window from %.1f of age: %.4f <= least average <= %.4f   (loops/retraced %.2f)"%(nm,rule,f,b[4]/v.t0,b[5]/v.t0,(b[2]+b[3])/b[1]))
            n0,lo,up=edge(v,rule); print("%-9s %-7s SJ, last slice: %.4f <= W <= %.4f ; 'earlier' state %.4f"%(nm,rule,lo/v.t0,up/v.t0,2*up/v.t0))
    print("\nIf the web runs on into the future: links from today to points up to scale factor af (plain rule)")
    for af in (1.5,2,5,10,30,100):
        v=U(Om,Or,OL,aend=af); Jf=v.J(u.eta0,u.eta0,v.eta0,'plain',800)[0]; print("af=%5g  time ahead %.2f Hubble times  future/past links = %.3g   J_f/af^2 = %.3f"%(af,v.t0-u.t0,Jf/u.J(u.eta0,0,u.eta0,'plain')[0],Jf/af**2))
