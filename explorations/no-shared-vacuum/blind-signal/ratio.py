"""Link rule / true retarded Green function on the light cone, flat FRW.
R = a_x a_y / sqrt(6 int_0^1 w(1-w) a(eta_x + w D)^4 dw), w linear in CONFORMAL time.
Three routes: (A) quadrature in ln a; (B) ODE in eta + Gauss-Legendre in w; and
(C) finite density: exact interval volume (ball-ball overlap), no thin-interval limit."""
import numpy as np
from scipy.integrate import quad, solve_ivp
Om=0.315; h=0.674; c=299792.458
Or=2.472e-5*(2.7255/2.7255)**4*(1+0.22710731766*3.046)/h**2   # photons + 3.046 massless neutrinos
def E(a,Or): return np.sqrt(Om/a**3+Or/a**4+1-Om-Or)           # H/H0
def cosmo(Or):
    # u=ln a ; d eta = du/(a E) in units 1/H0
    def eta(a1,a2): return quad(lambda u: 1/(np.exp(u)*E(np.exp(u),Or)),np.log(a1),np.log(a2),epsabs=0,epsrel=1e-12,limit=400)[0]
    return eta
def R_A(z,Or):
    eta=cosmo(Or); ax=1/(1+z); D=eta(ax,1.)
    f=lambda u:(lambda a: eta(ax,a)*eta(a,1.)*a**4/(a*E(a,Or)))(np.exp(u))
    # split range: integrand peaks at late times
    I=quad(f,np.log(ax),0,epsrel=1e-9,limit=400)[0]
    return ax/np.sqrt(6*I/D**3), D
def a_of_eta(z,Or):
    D=cosmo(Or)(1/(1+z),1.)
    s=solve_ivp(lambda t,a:-a*a*E(a,Or),[0,D],[1.],method='DOP853',rtol=1e-12,atol=1e-14,dense_output=True)
    return D,(lambda t:s.sol(t)[0])                             # t = look-back conformal time
def R_B(z,Or):
    D,a=a_of_eta(z,Or); x,w=np.polynomial.legendre.leggauss(300); x=(x+1)/2; w=w/2
    return a(D)*a(0)/np.sqrt(6*np.sum(w*x*(1-x)*a(x*D)**4))
def lens(R1,R2,d):
    if d>=R1+R2: return 0.
    if d<=abs(R1-R2): return 4/3*np.pi*min(R1,R2)**3
    return np.pi*(R1+R2-d)**2*(d*d+2*d*(R1+R2)-3*(R1-R2)**2)/(12*d)
def V_exact(a,D,r,N=400):
    # piecewise: ball inside other ball for t<(D-r)/2 or t>(D+r)/2, overlap between
    x,w=np.polynomial.legendre.leggauss(N); t1=(D-r)/2; t2=(D+r)/2; tot=0
    for lo,hi in((0,t1),(t1,t2),(t2,D)):
        t=lo+(hi-lo)*(x+1)/2
        tot+=np.sum(w*(hi-lo)/2*a(t)**4*np.array([lens(ti,D-ti,r) for ti in t]))
    return tot
def R_C(z,Or,eps):
    """fix source, average over the observer's position across the cone at fixed eta: int dr r^2 <L> over int r^2 G.
    eps = typical s^2/D^2 of the links"""
    D,a=a_of_eta(z,Or); ax=a(D); m=(ax/R_B(z,Or))**2            # <a^4>
    rho=24/(np.pi*m*(eps*D*D)**2)
    x,w=np.polynomial.legendre.leggauss(40); q=5*(x+1)/2; wq=5*w/2  # q = s^2/(eps D^2)
    s2=q*eps*D*D; r=np.sqrt(D*D-s2)
    P=np.array([np.exp(-rho*V_exact(a,D,ri)) for ri in r])
    num=np.sqrt(rho/6)/(2*np.pi)*np.sum(wq*eps*D*D*P*r/2)       # int r^2 dr = int r ds2/2
    return num/(D/2/(2*np.pi*ax))
if __name__=="__main__":
    print("Omega_r",Or,"c/H0 Mpc",c/67.4)
    print("   z     R(rad,A)   R(rad,B)  R(no rad)   R^2    1/R    dmod    D_C Mpc")
    for z in(0.1,0.5,1,2,5,1100):
        ra,D=R_A(z,Or); rb=R_B(z,Or); r0=R_A(z,0.)[0]
        print(f"{z:6} {ra:.6g} {rb:.6g} {r0:.6g} {ra*ra:.4g} {1/ra:.5g} {-5*np.log10(ra):.4g} {D*c/67.4:.1f}",flush=True)
    print("finite density, exact volumes: z, eps, R_C")
    for z in(0.5,1,2,5): print(z,[round(R_C(z,Or,e),6) for e in(3e-2,1e-2,1e-3,1e-4)],round(R_B(z,Or),6),flush=True)
    # controls: de Sitter a=1/(1+t) (t look back, H0=1) and matter a=(1-t/2)^2, and closed form check
    x,w=np.polynomial.legendre.leggauss(200); x=(x+1)/2; w=w/2
    for nm,a,D in(("dS",lambda t:1/(1+t),1.),("matter z=3",lambda t:(1-t/2)**2,1.),("stiff-phantom a=1/(1+t-0.2t^2)",lambda t:1/(1+t-.2*t*t),1.)):
        print(nm,a(D)/np.sqrt(6*np.sum(w*x*(1-x)*a(x*D)**4)))
