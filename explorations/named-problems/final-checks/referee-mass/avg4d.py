# 4D, density 1. (A) The AVERAGE of the mass-inserted link propagator K(1+m^2K)^{-1}, K=c*links, c=1/(2 pi sqrt6).
# Method 1: root of 1+m^2 c Lbar(p)=0 with Re p>0. Method 2: time stepping of the zero-momentum mode.
# (B) Average of the direct count kernel f(n)=-m J1(m tau_n)/(4 pi tau_n) against the continuum function.
import numpy as np
from mpmath import mp, mpf, mpc, quad, besselk, exp, pi, sqrt, findroot, log, linspace
from scipy.special import j1
from scipy.stats import poisson
mp.dps=20; c=1/(2*pi*sqrt(6)); kap=12*c
Lb=lambda p:4*pi*quad(lambda t:t**3*besselk(1,p*t)/(p*t)*exp(-pi*t**4/24),linspace(0,6,13))
print("c*Lbar(p)*p^2 at p=0.05:",c*Lb(mpf('.05'))*mpf('.05')**2)
def vol(m,T=None):
    # zero-momentum mode: phi = l - m^2 l*phi, l(t)=c 4pi int_0^t r^2 exp(-pi (t^2-r^2)^2/24) dr ; phi continuum = sin(mt)/m
    dt=0.02 if m>=.5 else 0.04; n=int(T/dt); t=np.arange(n+1)*dt; x,w=np.polynomial.legendre.leggauss(400)
    l=np.zeros(n+1)
    for i in range(1,n+1):
        # put nodes in s=t-r, where the integrand lives near s=0
        smax=min(t[i],max(6.0/ max(t[i],1),0)*1.0+ (0 if t[i]>3 else t[i])); s=smax*(x+1)/2; r=t[i]-s
        l[i]=4*np.pi*float(c)*np.sum(w*smax/2*r*r*np.exp(-np.pi*(t[i]**2-r*r)**2/24))
    ph=np.zeros(n+1)
    for i in range(1,n+1): ph[i]=l[i]-m*m*dt*np.dot(l[1:i],ph[i-1:0:-1])
    return t,ph
for m,T in ((0.3,160),(0.5,60),(1.0,24)):
    p=findroot(lambda p:1+m*m*c*Lb(p),mpc(kap*pi*m**3/4,m))
    t,ph=vol(m,T); a=np.abs(ph); pk=[i for i in range(1,len(a)-1) if a[i]>a[i-1] and a[i]>=a[i+1] and t[i]>T/4]
    s=np.polyfit(t[pk],np.log(a[pk]),1)[0]
    print(f"m={m}: root p={complex(p):.5f}, small-m formula Re p = 3 c pi m^3 = {float(3*c*pi*m**3):.5f}, fitted growth of the averaged mode={s:.5f}")
for m in (0.1,0.3,1.0,3.0):
    tau=np.linspace(0.3,30,300); V=np.pi*tau**4/24; f=-m*j1(m*tau)/(4*np.pi*tau); e=np.zeros_like(tau); e2=e.copy()
    for i,v in enumerate(V):
        lo=max(0,int(v-12*np.sqrt(v)-20)); n=np.arange(lo,int(v+12*np.sqrt(v)+40)); q=poisson.pmf(n,v); tn=(24*n/np.pi)**.25
        fn=np.where(n>0,-m*j1(m*tn)/(4*np.pi*np.where(n>0,tn,1)),-m*m/8/np.pi); e[i]=q@fn; e2[i]=q@fn**2
    k=m*m/8/np.pi
    print(f"m={m}: max|E f - f|/(m^2/8pi)={np.abs(e-f).max()/k:.4f}, at tau={tau[np.abs(e-f).argmax()]:.2f}; max |Ef-f|/k beyond tau=10: {np.abs(e-f)[tau>10].max()/k:.5f}; E f^2 tau^3 at tau=30 /(m/(16 pi^3))={e2[-1]*30**3/(m/16/np.pi**3):.3f}")
