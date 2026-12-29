"""Forced noise when a rule need only be exact for a sub-family of 2D conformal factors.
Trick: E[E(S|info)^2] = E[S S'], S and S' on two webs sharing the info, independent otherwise.
info = all | point times only | counts in square (u,v) cells.  m=1, flat base, y=(0,0), x=(tau,0)."""
import numpy as np, sys
from scipy.special import iv, jv
from scipy.integrate import quad
from scipy.optimize import brentq
rng=np.random.default_rng(4)
def Wex(tau,rho):
    c=.5/rho; kap=brentq(lambda k:k*np.sqrt(k*k+4)-c,0,10)
    # nu=4 sin^2(th): s=2 sin2th, dnu=2 s dth ... nu=4sin^2 th, s=sqrt(nu(4-nu))=2 sin 2th, dnu=4 sin2th dth
    f=lambda t:(2*np.sin(2*t))*jv(0,2*np.sin(t)*tau)/((2*np.sin(2*t))**2+c*c)*4*np.sin(2*t)
    I=quad(f,0,np.pi/2,limit=2000)[0]
    return c*iv(0,kap*tau)/(4*np.sqrt(4+c*c))+I/(4*np.pi),kap
def S(u,v,rho):
    o=np.argsort(u); v=v[o]; n=len(v); f=np.ones(n)
    for i in range(n): f[i]=1-(.5/rho)*f[:i][v[:i]<v[i]].sum()
    return .5*(1-(.5/rho)*f.sum())
def run(tau,rho,M,cells):
    L=tau/np.sqrt(2); out=[]
    for _ in range(M):
        n=rng.poisson(rho*L*L); u,v=rng.random((2,n))*L
        s=S(u,v,rho); r=[s*s]
        t=(u+v)/np.sqrt(2); hw=np.minimum(t,tau-t); x=(2*rng.random(n)-1)*hw
        r.append(s*S((t+x)/np.sqrt(2),(t-x)/np.sqrt(2),rho))
        for k in cells:
            h=L/k; r.append(s*S((np.floor(u/h)+rng.random(n))*h,(np.floor(v/h)+rng.random(n))*h,rho))
        out.append(r)
    a=np.array(out); return a.mean(0),a.std(0)/np.sqrt(M)
for tau,rho,M in [(4,1,200000),(8,1,200000),(12,1,100000),(16,2,40000)]:
    L=tau/np.sqrt(2); cells=[8,4,2]
    a,e=run(tau,rho,M,cells); W,k=Wex(tau,rho)
    b=.25*(np.e*tau/2)**(1/rho)
    print(f"tau={tau} rho={rho} kappa={k:.4f} G^2={(.5*jv(0,tau))**2:.4f} W={W:.4f} | web {a[0]:.4f}({e[0]:.4f}) | times only {a[1]:.4f}({e[1]:.4f}) bound {b:.3f} | "+
      " ".join(f"cells side {L/c:.2f} ({rho*(L/c)**2:.1f} pts): {x:.4f}({y:.4f})" for c,x,y in zip(cells,a[2:],e[2:])),flush=True)
