"""Referee 1. Sprinkled intervals of a plane wave whose tide rotates (matrices at different times do not commute).
Order is tested pair by pair with the two-point action, never with b or c. n=8 points, all five patterns of G4, against the formula."""
import numpy as np, importlib.util
sp=importlib.util.spec_from_file_location('rays',__file__.replace('-plane','-rays')); R=importlib.util.module_from_spec(sp); sp.loader.exec_module(R)
from scipy.interpolate import CubicSpline
from math import comb
rng=np.random.default_rng(5)
A=R.rot(1.2,2.6,4.); ray=R.Ray(A); X,q=R.means(ray); th=sum(c*q[k] for k,c in R.G4.items())/X
g=np.linspace(0,1,4001); st=ray.pc[0][2]; spl=CubicSpline(g,st(g).T)
def MM(t): z=spl(t).reshape(t.shape+(4,4)); return z[...,:2,:2],z[...,:2,2:],z[...,2:,:2],z[...,2:,2:]   # P,Q,P',Q'
T=lambda m:np.swapaxes(m,-1,-2)
inv=np.linalg.inv; qf=lambda z,S:np.einsum('...i,...ij,...j',z,S,z)
w=g[1:-1]; dens=ray.b(np.ones_like(w),w)*ray.b(w,0*w); cdf=np.concatenate([[0],np.cumsum((np.r_[0,dens]+np.r_[dens,0])/2)]); cdf/=cdf[-1]
P1,Q1,_,_=MM(np.array(1.))
def trans(m1,m0):   # E,F,E',F' from t0 to t1 : Z1=F z0+E z0'
    P,Q,Pd,Qd=m1; p,qq,pd,qd=m0
    return Q@T(p)-P@T(qq), P@T(qd)-Q@T(pd), Qd@T(p)-Pd@T(qq), Pd@T(qd)-Qd@T(pd)
def act(z0,z1,m1,m0):
    E,F,Ed,Fd=trans(m1,m0); d0=np.einsum('...ij,...j',inv(E),z1-np.einsum('...ij,...j',F,z0)); d1=np.einsum('...ij,...j',Fd,z0)+np.einsum('...ij,...j',Ed,d0)
    return ((z1*d1).sum(-1)-(z0*d0).sum(-1))/2
def batch(N,n=8):
    t=np.clip(np.interp(rng.random((N,n)),cdf,g),1e-4,1-1e-4); m=MM(t); P,Q,Pd,Qd=m
    Sx=Qd@inv(Q); Ey=Q@T(P1)-P@T(Q1); Eyd=Qd@T(P1)-Pd@T(Q1); Sy=-Eyd@inv(Ey)
    K=Sx+Sy; K=(K+T(K))/2; ev,V=np.linalg.eigh(K); r2=1-np.sqrt(rng.random((N,n))); ph=2*np.pi*rng.random((N,n)); r=np.sqrt(2*r2)
    z=np.einsum('...ij,...j',V,np.stack([r*np.cos(ph),r*np.sin(ph)],-1)/np.sqrt(ev)); v=qf(z,Sx)/2+(1-r2)*rng.random((N,n))
    dn=np.zeros((N,n)); up=np.zeros((N,n))
    for i in range(n):
        for j in range(n):
            if i==j: continue
            ok=t[:,j]>t[:,i]; ii=np.where(ok)[0]; pick=lambda k:tuple(x[ii,k] for x in m)
            a=act(z[ii,i],z[ii,j],pick(j),pick(i)); o=v[ii,j]-v[ii,i]>=a; dn[ii,j]+=o; up[ii,i]+=o
    C=lambda a,k:np.prod([(a-i)/(i+1) for i in range(k)],0) if k else 1+0*a
    return {(j,k):((C(dn,j)*C(up,k)+C(dn,k)*C(up,j))/2).mean(1)/comb(n-1,j)/comb(n-1-j,k) for j,k in R.G4}
from scipy.special import beta
from math import factorial as f
fl={(j,k):6*beta(2+2*j,2+2*k)*2*f(2*j)*f(2*k)/f(2*j+2*k+2) for j,k in R.G4}
B=[batch(20000) for _ in range(50)]; tot={k:np.concatenate([b[k] for b in B]) for k in R.G4}; G=sum(c*tot[k]/fl[k] for k,c in R.G4.items())/X; N=len(G)
for k in R.G4: print(' q%d%d formula %.5f  sprinkled %.5f +- %.5f'%(k+(q[k],(tot[k]/fl[k]).mean(),(tot[k]/fl[k]).std()/N**.5)))
print(' links %.5f  G4 formula %.4f  sprinkled at n=8: %.4f +- %.4f'%(1/X,th,G.mean(),G.std()/N**.5))
