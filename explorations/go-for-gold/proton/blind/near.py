# analytic near-zero of ALL nucleon channels: a ~ d3+eps d2 (perp u,d1), d1c ~ d3 - r eps d2, d2c perp d1
import numpy as np
from hide import *
import life
np.set_printoptions(precision=3)
for r in (.2,1,4):
    U=np.eye(3,dtype=complex);D=V.copy();u,d1,d2,d3=U[:,0],D[:,0],D[:,1],D[:,2]
    a=np.cross(u,d1).conj();a/=np.linalg.norm(a);t=d3.conj()@a;a=a*abs(t)/t;eps=d2.conj()@a
    q=d3-r*eps*d2;q/=np.linalg.norm(q);d2c=d2-q*(q.conj()@d2);d2c/=np.linalg.norm(d2c)
    M=(comp((0,a)),comp((0,q),(1,d2c)),comp((2,u)),U,D,comp((2,a)),np.eye(3,dtype=complex));c=channels(M,r,1.)
    print('r',r,'eps %.5f'%abs(eps),{k:'%.1e'%v for k,v in c.items()},'predict c3=k1^2(1+r)eps^2=%.2e'%(r*(1+r)*abs(eps)**2))
    if r==1:
        k,n=c['p>K+ nu'],c['n>K0 nu ']
        for nm,x,m,mk in(('p>K+nu',k,life.mp,life.mKp),('n>K0nu',n,life.mn,life.mK)):
            tau=life.T(life.G(x,1,m,mk,1e16));lim={'p>K+nu':5.9e33,'n>K0nu':7.8e32}[nm];print('  ',nm,'tau(1e16)=%.1e yr; MX limit %.1e GeV'%(tau,1e16*(lim/tau)**.25))
print('optimum all-7 amplitude 1.9e-5: tau ~ %.1e'%life.T(life.G(1.9e-5,1,life.mp,life.mKp,1e16)))
print('SU5 optimum 3.25e-4: tau ~ %.1e'%life.T(life.G(3.25e-4,1,life.mp,life.mKp,1e16)))
print('symmetric Yukawas: k1^2/k2^2, G(K+nu)/G(pi+nu), G(n K0 nu)/G(p pi+ nu), tau(pi+nu) for MXp=1e16')
Vd,Vs=abs(V[0,0]),abs(V[0,1])
for r in (.1,.5,1,2,10,1e6):
    g=lambda w2,m,mk:m*w2*(1-mk**2/m**2)**2
    pi=g(W['pip']**2*(r*r*Vd**2+1+2*r*Vd**2),life.mp,life.mpi);K=g(r*r*(W['us_d']**2*Vd**2+W['ud_s']**2*Vs**2),life.mp,life.mKp);K0=g(r*r*(W['ds_u']**2*Vd**2+W['ud_s']**2*Vs**2),life.mn,life.mK)
    print('  %7g %.4f %.4f'%(r,K/pi,K0/pi))
# check symmetric formula numerically
U=np.eye(3,dtype=complex);D=V;E=comp();K=lambda:np.diag(np.exp(2j*np.pi*rng.random(3)));c=channels((U@K(),D@K(),E@K(),U,D,E,np.eye(3)),1.,1.);print(c['p>pi+ nu']/(W['pip']*np.sqrt(1+3*Vd**2)),c['p>K+ nu']/np.hypot(W['us_d']*Vd,W['ud_s']*Vs))
