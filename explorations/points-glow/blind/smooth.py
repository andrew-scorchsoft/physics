"""Ordinary smooth Minkowski spacetime, same Gaussian window g=exp(-(t^2+x^2)/2 sigma^2), sigma=0.1T, Minkowski vacuum, normal ordered.
q_k = int int g g' W^k / int g^2 in units rho=1 (compare with q3,q4 on points). = pref * int prod dk/((2pi)^(D-1) 2w) exp(-s^2(Omega^2+K^2))."""
import numpy as np
r=np.random.default_rng(0); n=4_000_000
def q(D,m,k,s):
    # sample each momentum: 2D rapidity-like / 4D gamma radial with importance
    if D==2:
        L=12.; y=(r.random((k,n))-.5)*2*L; om=m*np.cosh(y); p=m*np.sinh(y); w=(2*L/(4*np.pi))**k; E=om.sum(0);P2=p.sum(0)**2; pref=4*np.pi*s*s
        f=w*np.exp(-s*s*(E**2+P2))
    else:
        al=1.2*s; kk=r.gamma(2.,1/al,(k,n)); pdf=al**2*kk*np.exp(-al*kk); d=r.normal(size=(k,n,3)); d/=np.linalg.norm(d,axis=2)[...,None]
        om=np.sqrt(kk**2+m*m); w=(4*np.pi*kk**2/((2*np.pi)**3*2*om)/pdf).prod(0); E=om.sum(0); P2=((kk[...,None]*d).sum(0)**2).sum(1); pref=16*np.pi**2*s**4
        f=w*np.exp(-s*s*(E**2+P2))
    return pref*f.mean(),pref*f.std()/n**.5
print("2D: m2 k T q +-")
for m2 in (.04,.25,1.):
    for k in (3,4): print(m2,k,["T=%.0f: %.2e"%(T,q(2,np.sqrt(m2),k,.1*T)[0]) for T in (22.4,44.7,89.4,126.5)])
print("4D"); n=400000
for m2 in (0,1.):
    for k in (3,4): print(m2,k,["T=%.1f: %.2e"%(T,q(4,np.sqrt(m2),k,.1*T)[0]) for T in (6.6,13.2,18.7,24.9,41.8)])
