"""Decorrelation of R(0,y), R(0,y') for the link rule in D=3: cov = exp(-2V)(exp(I)-1),
V = volume of [0,y], I = volume of [0,y] n [0,y'], at hyperbolic distance d. density 1, tau=tau'=1.5"""
import numpy as np
rng=np.random.default_rng(3); t=1.5; N=4_000_000
R=t; q=np.c_[rng.uniform(0,t,N),rng.uniform(-t/2,t/2,(N,2))]
inI=(np.hypot(q[:,1],q[:,2])<np.minimum(q[:,0],t-q[:,0])); q=q[inI]; box=t**3; V=box*inI.mean()
for d in (0,.5,1,2,3,4,5,6):
    y=np.array([t*np.cosh(d),t*np.sinh(d),0]); w=y-q
    I=box*((w[:,0]>0)&(w[:,0]**2>w[:,1]**2+w[:,2]**2)).sum()/N
    print(f"d={d}: V={V:.4f} (exact {np.pi*t**3/12:.4f}) overlap {I:.5f}  correlation {(np.exp(I)-1)/(np.exp(V)-1):.4f}")
