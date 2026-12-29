"""Closed form E|G_zeta|^2 with zeta constant on (u,v) cells, circular complex, variance 1/(rho*area).
Compare with shared.py (webs sharing cell counts).  Also REAL zeta of the same variance, which should differ."""
import numpy as np
rng=np.random.default_rng(6)
def G2(tau,rho,k,M,real=False,sub=0):
    L=tau/np.sqrt(2); n=max(1,int(np.ceil(48/k)))*k; h=L/n; sd=1/np.sqrt(rho*(L/k)**2)
    z=rng.normal(size=(M,k,k))*sd if real else (rng.normal(size=(M,k,k))+1j*rng.normal(size=(M,k,k)))*sd/np.sqrt(2)
    a=np.repeat(np.repeat(1+z,n//k,1),n//k,2)*h*h/2/4
    row=np.full((M,n+1),.5,dtype=a.dtype)
    for i in range(n):
        new=np.full_like(row,.5)
        for j in range(n):   # 2 du dv phi = -mu phi, trapezoid (implicit) box
            q=a[:,i,j]; new[:,j+1]=(row[:,j+1]+new[:,j]-row[:,j]-q*(row[:,j]+row[:,j+1]+new[:,j]))/(1+q)
        row=new
    w=abs(row[:,-1])**2; return w.mean(),w.std()/np.sqrt(M)
for tau,rho in [(4,1),(8,1),(12,1)]:
    for k in (8,4,2):
        c=G2(tau,rho,k,40000); r=G2(tau,rho,k,40000,True)
        print(f"tau={tau} rho={rho} cell side {tau/2**.5/k:.2f}: complex {c[0]:.4f}({c[1]:.4f})  real {r[0]:.4f}({r[1]:.4f})",flush=True)
