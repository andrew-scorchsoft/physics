"""Forced noise for exactness on every a(t): closed form with zeta(t) complex, covariance delta(t-t')/(rho*width(t)).
Mode sum: G = J0(tau)/2 + int dk/2pi (f_k - sin(w tau)/w)."""
import numpy as np
from scipy.special import jv
rng=np.random.default_rng(7)
def run(tau,rho,M,n):
    dt=tau/n; t=(np.arange(n)+.5)*dt; wd=2*np.minimum(t,tau-t)
    K=60.; nk=int(K*tau/np.pi*3); k=(np.arange(nk)+.5)*K/nk; w=np.sqrt(1+k*k); c,s=np.cos(w*dt),np.sin(w*dt)
    out=[]
    for r in range(M):
        z=(rng.normal(size=n)+1j*rng.normal(size=n))/np.sqrt(2*rho*wd*dt)
        # half free step, kick, half free step (one kick per slice: no self-return)
        f=np.zeros(nk,complex); p=np.ones(nk,complex); ch,sh=np.cos(w*dt/2),np.sin(w*dt/2)
        for i in range(n):
            f,p=f*ch+p*sh/w,-f*w*sh+p*ch
            p=p-dt*z[i]*f
            f,p=f*ch+p*sh/w,-f*w*sh+p*ch
        g=.5*jv(0,tau)+2*np.sum(f-np.sin(w*tau)/w)*(K/nk)/(2*np.pi); out.append(abs(g)**2)
    a=np.array(out); return a.mean(),a.std()/np.sqrt(M)
for tau,rho,n in [(4,1,400),(8,1,800),(12,1,1200),(16,2,1600),(32,1,2000),(64,1,3000)]:
    m,e=run(tau,rho,1500 if tau<30 else 500,n)
    print(f"tau={tau} rho={rho}: times-only forced noise {m:.4f}({e:.4f}); bound {.25*(np.e*tau/2)**(1/rho):.2f}",flush=True)
