"""Proposition A (switch in time, D=4), numbers. rms K(y,x) <= H_b(T) + D [ I1 + sqrt(I2/rho) ],
 H_m(V)=max_{j=0,1} (E k_m(N+j)^2)^{1/2}, N Poisson(rho V);  I1=int H_a(y,z)H_b(z,x) d4z, I2=int H_a^2 H_b^2 d4z over I(y,x) (whole interval, so any switch surface).
 d4z = (pi r/T) ds1 ds2, s1=t^2-r^2, s2=(T-t)^2-r^2, r^2=t^2-s1, t=(T^2+s1-s2)/(2T).
 The noise alone is at least the size of the I2 term restricted to the early side if the jumps don't cancel it."""
import numpy as np
from avg import *
from scipy.interpolate import interp1d
def H2(V,mu,rho):
    a=np.sqrt(rho)/(2*np.pi*np.sqrt(6)); f=lambda n:np.where(n==0,a,0)-fcount(n,mu,rho); r=[]
    for j in (0,1):
        s=np.sqrt(V)
        n=np.arange(0,int(V+12*s+30)) if V<400 else np.arange(int(V-9*s),int(V+9*s),max(1,int(s/25)))
        lp=(n*np.log(V) if V>0 else np.where(n==0,0,-np.inf))-V-gammaln(n+1.); p=np.exp(lp-lp.max());p/=p.sum(); r.append(np.sum(p*f(n+j)**2))
    return max(r)
def go(T,rho=1.,a=1.,b=2.):
    S=np.concatenate([np.linspace(0,8,400)**1,np.linspace(8,T*T*1.001,3000)[1:]]) if T*T>8 else np.linspace(0,T*T*1.001,800)
    h=[interp1d(S,[H2(C*rho*s*s,m,rho) for s in S]) for m in (a,b)]
    # integrate over (sqrt s1, sqrt s2) with allowed region r^2>=0
    x,w=gl(700); u=(x+1)*T/2; w=w*T/2; U1,U2=np.meshgrid(u,u,indexing='ij'); s1,s2=U1**2,U2**2
    t=(T*T+s1-s2)/(2*T); r2=t*t-s1; ok=(r2>0)&(t>0)&(t<T); J=np.where(ok,np.pi*np.sqrt(np.maximum(r2,0))/T,0)*4*U1*U2*np.outer(w,w)
    A=h[0](u*u)[:,None]; B=h[1](u*u)[None]
    vol=J.sum()/(np.pi/24*T**4)
    I1=(J*np.sqrt(A*B)).sum(); I2=(J*A*B).sum(); I2e=(J*A*B*(t<T/2)).sum()
    return vol,np.sqrt(H2(C*rho*T**4,b,rho)),I1,np.sqrt(I2/rho),np.sqrt(I2e/rho)
if __name__=="__main__":
    print("rho=1, labels 1 and 2.  T  volume check  H_b  I1  sqrt(I2/rho)  bound on rms  | shot-noise term of the early half (t<T/2)")
    for T in (6,10,20,40,80,160,320):
        v,H,I1,I2,I2e=go(T); print(f"{T:4d} {v:.4f} {H:.5f} {I1:.4f} {I2:.5f}  {H+I1+I2:.4f} | {I2e:.5f}",flush=True)
