"""A mass that switches in time, D=2, rho=1. mu(x)=m1^2 for t<0, m2^2 for t>0. No step-by-step insertion.
Rule ("one crossing"):  G(y,x) = K2(y,x) - sum_z K2(z,x) (m1^2-m2^2)/rho K1(y,z),  z over earlier points with the old mass,
Ka(n) = (1/2) L_n(m_a^2/2 rho). It is Duhamel's formula with each free factor replaced by a quiet count kernel.
Compared with putting all of the mass in by insertion, and with inserting only the difference (m1^2-m2^2) on top of K2.
Source at (-T/2,0), field at (+T/2,0). Exact average: the same formula with (1/2)J0, by quadrature."""
import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import eval_laguerre,j0
rng=np.random.default_rng(3)
def exact(T,m1,m2,n=1600):
    L=T/np.sqrt(2); g=(np.arange(n)+.5)*L/n; u,v=np.meshgrid(g,g,indexing='ij'); pre=(u+v)<L
    J1=.5*j0(m1*np.sqrt(2*u*v)); J2=.5*j0(m2*np.sqrt(2*(L-u)*(L-v)))
    w=np.where(pre,1.,0); 
    return .5*j0(m2*T)-(m1**2-m2**2)*(J1*J2*w).sum()*(L/n)**2
def web(T,m1,m2):
    L=T/np.sqrt(2); N=rng.poisson(L*L); u=rng.random(N)*L; v=rng.random(N)*L; o=np.argsort(u+v)
    u=np.r_[0,u[o],L]; v=np.r_[0,v[o],L]; pre=(u+v)<L
    C=((u[:,None]<u[None])&(v[:,None]<v[None])).astype(np.float32); n=np.rint(C@C).astype(int)
    c0=C[0]>0; cT=C[:,-1]>0
    k=lambda c,nn,m:np.where(c,.5*eval_laguerre(nn,m*m/2),0)
    a=k(c0,n[0],m1); b=k(cT,n[:,-1],m2); d=m1*m1-m2*m2
    one=.5*eval_laguerre(n[0,-1],m2*m2/2)-d*(b*pre*a).sum()
    V=np.where(pre,m1*m1,m2*m2)                              # all inserted: psi=G0(J - V psi)
    e=np.zeros(N+2); e[-1]=1
    y=np.linalg.solve(np.eye(N+2)+.5*C*V[None],.5*C@e)[0]
    K2=k(C>0,n,m2); q=np.linalg.solve(np.eye(N+2)+K2*(d*pre)[None],K2@e)[0]
    return one,q,y
for m1,m2 in ((0,1),(1,0),(.7,1.2)):
    print(f"m1={m1} m2={m2}:  T webs | exact | one crossing: mean+-err rms | difference inserted on K2: mean rms | all inserted: mean rms")
    for T,n in ((8,1500),(16,800),(24,400),(36,150),(48,50)):
        r=np.array([web(T,m1,m2) for _ in range(n)]); mu=r.mean(0); er=r.std(0)/n**.5; rm=np.sqrt((r**2).mean(0))
        print(f"   {T:3d} {n:5d} | {exact(T,m1,m2):+.4f} | {mu[0]:+.4f}+-{er[0]:.4f} {rm[0]:.4f} | {mu[1]:+.4f}+-{er[1]:.4f} {rm[1]:.4f} | {mu[2]:+.4f}+-{er[2]:.4f} {rm[2]:.4f}",flush=True)
