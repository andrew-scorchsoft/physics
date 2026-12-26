"""Referee's checks of R1, R3, R5, written from the claims alone (before opening the proofs)."""
import numpy as np
rng=np.random.default_rng(1)
def sph(n):
    x=rng.normal(size=(n,3)); return x/np.linalg.norm(x,axis=1)[:,None]
def boost(v,n,h):
    b=np.tanh(h); g=np.cosh(h); p=v@n
    return (v/g+np.outer(b+(1-1/g)*p,n))/(1+b*p)[:,None]
# R1a. isotropic null: TV from the exact density of the boosted law, by quadrature
for h in (.1,.5,1,2,4):
    b=np.tanh(h);c=np.linspace(-1,1,4000001)
    y=.5*np.abs(1/(np.cosh(h)**2*(1-b*c)**2)-1)*.5
    print("R1 isotropic null h=%.1f TV=%.6f tanh(h/2)=%.6f"%(h,((y[1:]+y[:-1])/2).sum()*(c[1]-c[0]),np.tanh(h/2)))
# R1b. try to beat the bound: smooth anisotropic null laws, exact-density TV averaged over n
N=np.arange(200000)+.5; ph=np.pi*(1+5**.5)*N; z=1-2*N/len(N); s=np.sqrt(1-z*z)
G=np.c_[s*np.cos(ph),s*np.sin(ph),z]      # equal-area grid
def inv_density(rho,n,h):
    c=G@n; D=1/(np.cosh(h)**2*(1-np.tanh(h)*c)**2)
    return rho(boost(G,n,-h))*D
for h in (.3,1.,2.):
  worst=9
  for trial in range(12):
    k=rng.uniform(0,30); a=sph(2)
    rho0=lambda x:np.exp(k*(x@a[0]-1))+(trial%3)*np.exp(k*(x@a[1]-1))+rng_c
    rng_c=[0,.05,1][trial%3]; Z=rho0(G).mean(); rho=lambda x:rho0(x)/Z
    tv=np.mean([.5*np.abs(inv_density(rho,n,h)-rho(G)).mean() for n in sph(60)])
    worst=min(worst,tv/np.tanh(h/2))
  print("R1 anisotropic null h=%.1f smallest mean TV / tanh(h/2) = %.4f"%(h,worst))
# atoms: single atom has TV 1 for a.e. n; interior atom likewise.
# R3. slabs |v.n_i|<=t must cover the unit ball; k boost axes equally spaced in a plane
v=sph(400000)
for k in (2,3,4,5):
    ax=np.array([[np.cos(np.pi*i/k),np.sin(np.pi*i/k),0] for i in range(k)])
    t=np.abs(v@ax.T).min(1).max(); print("R3 %d axes: t=%.4f speed needed=%.4f"%(k,t,2*t/(1+t*t)))


# R5. volume of a ball in H^3
from math import sinh,pi
for r in (.3,1,2):
    x=np.linspace(0,r,200001); y=4*pi*np.sinh(x)**2
    print("R5 V(%.1f)=%.5f formula %.5f"%(r,((y[1:]+y[:-1])/2).sum()*(x[1]-x[0]),pi*(sinh(2*r)-2*r)))
