"""Exact lower bound W(tau) for any unbiased rule on random labels, and exact second moment of the order-only rule K_m0.
W solves W = g + lam g*W, g = J0(m tau)^2/4, lam = sigma^2/rho.  Transform f^(k)=int f(tau) 2K0(k tau) tau dtau.
g^ = 1/(2k sqrt(k^2+4m^2)).  W(tau) by direct inversion; order-only version replaces J0^2 by E[L_N(s)^2]."""
import numpy as np, sys
from scipy.special import j0,k0,ive
from scipy.optimize import brentq
from scipy.integrate import quad
def kap(sig2,m2,rho): return np.sqrt(-2*m2+np.sqrt(4*m2**2+sig2**2/(4*rho**2)))
def EL2(s,lamN):               # E[L_N(s)^2], N~Poisson
    n=int(max(lamN)+12*np.sqrt(max(lamN))+30); L=np.zeros(n+1);L[0]=1;L[1]=1-s
    for k in range(1,n): L[k+1]=((2*k+1-s)*L[k]-k*L[k-1])/(k+1)
    from scipy.stats import poisson
    return np.array([np.sum(poisson.pmf(np.arange(n+1),l)*L**2) for l in lamN])
def volterra(g,lam,taus,T,M):
    """solve W=g+lam g*W for boost-invariant g on the uv square, W=W(uv): use Laplace-free iteration on radial grid.
    (g*W)(tau)= 1/2 int du dv g(sqrt(uv)) W(sqrt((T-u)(T-v)));"""
    r=np.linspace(0,T,M+1); gv=g(r); W=gv.copy()
    x,w=np.polynomial.legendre.leggauss(60); x=(x+1)/2; w=w/2
    # u=T sin^2(th) substitution not needed: integrand smooth
    X,Y=np.meshgrid(x,x); WW=np.outer(w,w)
    G=[np.interp(t*np.sqrt(X*Y),r,gv) for t in r]
    for it in range(400):
        new=np.array([gv[i]+lam*.5*r[i]**2*np.sum(WW*G[i]*np.interp(r[i]*np.sqrt((1-X)*(1-Y)),r,W)) for i in range(M+1)])
        d=np.max(abs(new-W)/abs(new).max()); W=new
        if d<1e-9: break
    return r,W
if __name__=="__main__":
    a,b,rho=0.5,1.5,1.0; m2=(a+b)/2; s2=(b-a)**2/4
    print("kappa (any rule, exact formula) =",kap(s2,m2,rho)," small-noise formula",s2/(4*np.sqrt(m2)*rho))
    T=40;M=160
    r,W=volterra(lambda t:.25*j0(np.sqrt(m2)*t)**2,s2/rho,None,T,M)
    r,Wo=volterra(lambda t:.25*EL2(m2/2/rho,rho*t**2/2),s2/rho,None,T,M)
    r,Wc=volterra(lambda t:.25*j0(np.sqrt(m2)*t)**2,(s2+m2**2)/rho,None,T,M)
    for t in (5,10,15,20,30,40):
        i=round(t/T*M); print(f"tau={t:3d}  W(lower bound)={W[i]:.5g}  exact E K_m0^2 (order only)={Wo[i]:.5g}  chain rule={Wc[i]:.5g}  G^2={.25*j0(np.sqrt(m2)*t)**2:.3g}")
    i=round(30/T*M); print("fitted growth rate, tau 30-40:",np.log(W[-1]/W[i])/10, np.log(Wo[-1]/Wo[i])/10)
