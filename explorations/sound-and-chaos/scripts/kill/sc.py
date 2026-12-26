# Charged scalar, n=2, conformal, unsourced, leading order in 1/q^2 (probe) backreaction.  R=(3/4-vB^2)/[(1/2)mu rho/(Ts)] ; bound violated if R>1. RN: R=3/8.
# L=-F^2/4-|d psi|^2/2-A^2 psi^2/2 - m2 psi^2/2, m2=-2, f=1-b^3
import numpy as np
from scipy.integrate import solve_ivp,trapezoid,cumulative_trapezoid as ct
from scipy.optimize import brentq
def shoot(p0,E0,D):
    # psi=b*F(b): use psi,A directly
    f=lambda b:1-b**3
    def rhs(b,y):
        p,dp,A,dA=y; F=f(b)
        # (F p'/b^2)' + A^2 p/(F b^2) - m2 p/b^4=0 ; A''=psi^2 A/(F b^2)
        return [dp,(-(-3*b*b)*dp+2*F*dp/b-A*A*p/F-2*p/b**2)/F,dA,p*p*A/(F*b*b)]
    h=1e-4; dp=2*p0/(3)     # at b=1: -3 dp +2p... regular: f'(1)dp = m2 p => dp= 2p/3
    # second-order terms
    y0=[p0-h*dp,dp,-h*E0,E0]
    s=solve_ivp(rhs,[1-h,1e-3],y0,method='LSODA',rtol=1e-9,atol=1e-12,dense_output=True)
    p,dp,A,dA=s.y[:,-1]; b=1e-3; be=(dp*b-p)/b**2; al=(2*p-b*dp)/b
    return (al if D==2 else be),s
for D in (1,2):
  print('Delta',D)
  for p0 in ([.05,.3,1,1.7,2.5,3.5] if D==2 else [.05,.3,.7,1.,1.4,2.]):
    g=np.linspace(-.2,-30,150); prev=None; root=None
    for a in g:
        v=shoot(p0,a,D)[0]
        if prev is not None and np.isfinite(v) and prev[1]*v<0: root=brentq(lambda x:shoot(p0,x,D)[0],prev[0],a); break
        prev=(a,v)
    if root is None: print(p0,'none'); continue
    s=shoot(p0,root,D)[1]; b=np.linspace(1e-3,1-1e-4,20001); p,dp,A,dA=s.sol(b); F=1-b**3
    u=b*b/4*(dp**2+A*A*p*p/F**2); w1=-dA*A; mu=A[0]-b[0]*dA[0]; rho=-dA[0]
    R=4.5*trapezoid(b*b*(u+w1),b)/(rho*mu); Rs=4.5*trapezoid(b*b*u,b)/(rho*mu)
    # Omega_s-Omega_n density at fixed mu in units: grand pot
    print('psi_h %.2f mu/(4piT)=%.4f T/sqrt(rho)=%.4f  R=%.4f (scalar part %.4f) min psi>0 %s'%(p0,mu/3,3/(4*np.pi)/np.sqrt(rho),R,Rs,p.min()>-1e-6))
