"""Thin-interval (high density) limit: strengths of the link rule and the test rule by exact 1-D integrals.
W(u)=cross-section weight along the ray; I-(u),I+(u)=volume factor of the sub-intervals either side of u."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import beta
from scipy.integrate import quad
g,wg=leggauss(120); G=(g+1)/2; WG=wg/2
JK=[(1,0),(2,0),(3,0),(2,2)]
C0=9251/192; C=[-2217/16,3795/28,-19305/448,-715/672]
def finish(amp,W,Im,Ip):
    """amp = true amplitude x (needed factor); W,Im,Ip arrays on G, flat values u(1-u), u^2/6, (1-u)^2/6"""
    A=6*np.sum(WG*W)                      # V/Vflat
    R=[]
    for j,k in JK:
        a=(Im/ (A/6))**j*(Ip/(A/6))**k; b=(Im/(A/6))**k*(Ip/(A/6))**j
        R.append(np.sum(WG*W*(a+b)/2)/np.sum(WG*W)/(6*beta(2*j+2,2*k+2)))
    link=amp/np.sqrt(A); B=C0+np.dot(C,R)
    return link,link*B,R
def frw(afun):
    """afun(u): scale factor at conformal fraction u (0=x,1=y)"""
    w=lambda u:afun(u)**4
    W=G*(1-G)*w(G)
    Im=np.array([u*u*np.sum(WG*G*(1-G)*w(u*G)) for u in G])
    Ip=np.array([(1-u)**2*np.sum(WG*G*(1-G)*w(u+(1-u)*G)) for u in G])
    return finish(afun(0.)*afun(1.),W,Im,Ip)
class Cosmo:
    def __init__(s,Om=0.315,h=0.674,rad=True):
        s.Om=Om; s.Or=4.18e-5/h**2 if rad else 0.; s.OL=1-s.Om-s.Or   # photons + 3 massless neutrinos
        # solve da/deta = sqrt(Or+Om a+OL a^4) from a=1 backwards, (c/H0=1), by RK4 + dense table
        from scipy.integrate import solve_ivp
        f=lambda e,a:np.sqrt(s.Or+s.Om*a+s.OL*a**4)
        s.sol=solve_ivp(f,[0,-2.9],[1.],rtol=1e-12,atol=1e-14,dense_output=True).sol
        s.solf=solve_ivp(f,[0,0.6],[1.],rtol=1e-12,atol=1e-14,dense_output=True).sol
    def a(s,e):
        e=np.asarray(e,float); return np.where(e<=0,s.sol(np.minimum(e,0).ravel())[0].reshape(e.shape),s.solf(np.maximum(e,0).ravel())[0].reshape(e.shape))
    def dist(s,z): return quad(lambda zz:1/np.sqrt(s.OL+s.Om*(1+zz)**3+s.Or*(1+zz)**4),0,z,epsabs=1e-13)[0]
    def ray(s,z):
        D=s.dist(z); return lambda u:s.a(np.asarray(u)*D-D)
def desitter(z):
    b=1.;a0=1+z       # a=1/|eta|
    return lambda u:1/(a0+(b-a0)*np.asarray(u,float))
def planewave(k):
    sk,sh=np.sin,np.sinh
    amp=1/np.sqrt(k/np.sin(k)*k/np.sinh(k))
    def X(L):  # int over sub-ray of length L of sqrt prod/..., arrays
        out=[]
        for l in np.atleast_1d(L):
            v=l*G; out.append(l*np.sum(WG*np.sqrt(sk(k*v)*sk(k*(l-v))*sh(k*v)*sh(k*(l-v))/(k**4)/(sk(k*l)*sh(k*l)/k**2))))
        return np.array(out)
    # sub-interval volume = pi e^2 X(L), e = excess in v; flat X=L^2/6
    W=np.sqrt(sk(k*G)*sk(k*(1-G))*sh(k*G)*sh(k*(1-G))/k**4/(sk(k)*sh(k)/k**2))
    return finish(amp,W,X(G),X(1-G))
if __name__=="__main__":
    print("coefficient sum",C0+sum(C))
    print("flat",frw(lambda u:np.ones_like(np.asarray(u,float)))[:2])
    zs=[.5,1,2,3,5]
    for z in zs: print("de Sitter z=%g link %.8f rule %.8f"%((z,)+frw(desitter(z))[:2]))
    for Om in (.315,.25,.30,.35):
        c=Cosmo(Om)
        for z in zs:
            l,r,R=frw(c.ray(z)); print("LCDM Om=%.3f z=%g link %.6f rule %.6f  R10,20,30,22="%(Om,z,l,r),np.round(R,6))
    c=Cosmo(.315,rad=False)
    for z in zs: print("no radiation z=%g link %.6f rule %.6f"%((z,)+frw(c.ray(z))[:2]))
    for z in zs: print("Einstein-de Sitter z=%g link %.6f rule %.6f"%((z,)+frw(lambda u:((1+z)**-.5+(1-(1+z)**-.5)*np.asarray(u,float))**2)[:2]))
    for k in (.01,.5,1.,1.4,1.8): l,r,R=planewave(k); print("plane wave k=%g link %.6f rule %.6f R="%(k,l,r),np.round(R,6))
