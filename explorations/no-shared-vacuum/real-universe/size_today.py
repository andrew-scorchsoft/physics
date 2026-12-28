"""Turn links.txt into metres, eV and rates. hbar = c = 1 lengths in metres unless said. Estimates, for the SJ state."""
import numpy as np, links as K, exact as X
from math import pi
u=K.U(K.Om,K.Or,K.OL); G=299792458.; lP=1.616255e-35; age=13.797e9*3.15576e7*G; hc=1.97327e-7 # eV m
print("age = %.3g l;  age^2 check H0 t0 = %.4f"%(age/lP,u.t0))
print("\nR(z) = averaged link rule / true field on a light ray; exact interval volumes at rho t^4 = 1e10 beside it; distance factor 1/R; dimming in magnitudes; brightness factor R^2")
rho=1e10/u.t0**4
for z in (.01,.1,.3,.5,1,1.5,2,3,5,1100):
    ey=np.interp(1/(1+z),u.at,u.etat); D=u.eta0-ey; A=float(u.A(np.array(ey),np.array(u.eta0))); R=1/((1+z)*A**.5)
    l,w=np.polynomial.legendre.leggauss(400); smax=min(D*D,(45/(rho*pi/24*A))**.5); s=smax*(l+1)/2
    I=(w*smax/2*np.sqrt(D*D-s)*np.exp(-rho*X.V(u,np.full_like(s,ey),u.eta0,np.sqrt(D*D-s)))).sum()/D
    print("z=%7g  R=%.5f  exact %.5f   1/R=%.4f  %.3f mag  R^2=%.3g"%(z,R,I*rho**.5/6**.5/(1+z),1/R,-5*np.log10(R),R*R))
print("\nSJ noise strength w = W l^4 = c * age * l, c = lower bound, best guess (0.625 of the ceiling, from web.txt), upper bound")
for nm,c in (("low",.0128),("guess",.0285),("high",.0456)):
    w=c*age*lP; s=w**.5
    print("%-5s W=%.2g l^-2  w=%.2g m^2  crossover sqrt(w)=%.1f um = %.3f eV"%(nm,c*age/lP,w,s*1e6,hc/s),end='')
    rc=3*(67.4e3/3.0857e22)**2/(8*pi*6.6743e-11)*G**2; print(" | noise energy = critical density (%.2g J/m^3) at blob sigma = %.1f um"%(rc,1e6*(w*3.16153e-26/(16*pi**2*rc))**(1/6)),end='')
    k=.75/hc; print(" | photons per mode, 0.75 eV, 10%% band: %.0f"%(w*k*.1*k/pi),end='')
    k=10.2/hc; print(" | H atom excited/decay, waves k<k0 only: %.1e; all k<1/(2 a0): %.1e"%(w*k*k/(5*pi),w/(5*pi*(2*5.29e-11)**5*k**3)))
w=.0285*age*lP; gG=(4*pi*6.6743e-11*1.67262e-27**2/(3.16153e-26))**.5
print("\nCoupling limits on g (Yukawa coupling to nucleons) from white-noise searches: lambda = g^2 c w/(4 pi r^2)^1.5; gravity strength = %.2g"%gG)
for r in (1e-7,1e-8,1e-9,1e-10,1e-15):
    f=lambda lam_over_r2:(lam_over_r2*r*r*(4*pi*r*r)**1.5/(G*w))**.5
    print("smoothing r=%.0e m: Majorana X-rays (lambda/r^2<0.494) g<%.1e = %.0e of gravity;  Neptune heat (6.6e-11 at 1e-7) g<%.1e = %.0e of gravity"%(r,f(.494),f(.494)/gG,f(6.6e3),f(6.6e3)/gG))
L=4e3; S=2*32*pi*lP**2*w/G
print("\nGravitational-wave strain noise if gravitons did this: averaged over (4 km)^3 %.0e, over a 4 km x 0.01 m^2 beam %.0e per sqrt(Hz)"%((S/L**3)**.5,(S/(L*.01))**.5))
aI=(K.Or**.5/(6e13*1.52e24/ (67.4e3/3.0857e22)))**.5   # H_I=6e13 GeV in s^-1, over H0
HI=K.Or**.5/aI**2; c0=float(u.A(np.array(1e-9),np.array(u.eta0)))
print("Inflation at H=6e13 GeV: scale factor at its end %.1e, links from today back into inflation (any N e-folds): %.0e"%(aI,2*pi*6**.5*(age/lP/u.t0)**2*u.eta0*aI**3/(3*HI*c0**.5)))
