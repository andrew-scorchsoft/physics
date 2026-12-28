"""Finite-density prediction for the sprinkling bins, using exact interval volumes (no thin-interval limit)."""
import sys,numpy as np
sys.path.insert(0,__file__.rsplit('/',1)[0]); import ratio as Q
D,a=Q.a_of_eta(2.,Q.Or); rho=2e8; e=np.linspace(0,D,9); x,w=np.polynomial.legendre.leggauss(24); x=(x+1)/2; w=w/2
tot=tt=0
for i in range(8):
    num=den=0
    for xi,wi in zip(x,w):
        t=e[i]+(e[i+1]-e[i])*xi; W=wi*(e[i+1]-e[i]); A=(a(t)/1)**2 if t<1e-3 else 6*np.sum(w*x*(1-x)*a(x*t)**4)
        smax=min(t*t,np.sqrt(24*14/(np.pi*rho*A))); y=(x)*smax; r=np.sqrt(np.maximum(t*t-y,0))
        P=np.array([np.exp(-rho*Q.V_exact(a,t,ri,40)) for ri in r])
        num+=W*a(t)**4*4*np.pi*np.sum(w*smax*P*r/2); den+=W*a(t)**3*t
    est=np.sqrt(rho/6)/(2*np.pi)*num; tot+=est; tt+=den; print("bin %d finite-density prediction %.4f"%(i+1,est/den))
print("whole cone %.4f"%(tot/tt))
