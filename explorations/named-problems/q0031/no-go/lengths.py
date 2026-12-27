"""Numbers: averaged pole of Johnston's 4D massive propagator, growth times, the length bound with finite age and with blurring."""
import numpy as np
a0=1/(2*np.pi*6**.5)
import scipy.special as sp
_x,_w=np.polynomial.legendre.leggauss(400); _s=(_x+1)*2.7; _w=_w*2.7
def e(Z): q=np.sqrt(complex(Z)); return 4*np.pi/q*np.sum(_w*_s**2*np.exp(-np.pi/24*_s**4)*sp.kv(1,q*_s))
print("averaged massive propagator: root of 1+m^2 a e(Z)=0, growth rate Re sqrt Z, against (sqrt6/4) m^3, and noise rate .1275 m^2")
a0=float(a0); z=None
for m2 in (.01,.03,.043,.1,.3,1.,2.,4.):
    f=lambda Z:1+m2*a0*e(Z); z=complex(-m2,1.2*m2*m2) if z is None else z*m2/last; last=m2
    for _ in range(60): h=1e-5*abs(z); z-=f(z)*2*h/(f(z+h)-f(z-h))
    print(f"  m^2 l^2={m2}: Z={z:.4f} |f|={abs(f(z)):.0e} rate {np.sqrt(z).real:.5f}  leading {.25*6**.5*m2**1.5:.5f}  noise {.1275*m2:.5f}")
l=1.616e-35; c=2.998e8; T=13.8e9*3.156e7; sig=2*1.2867; aL=1.51817
for nm,lam in (("electron mass",3.8616e-13),("proton mass",2.1031e-16)):
    s=(2*np.pi*6**.5)**-.5*l/lam**2
    # blurred over L=lam: relative variance = (m l)^4/(4 pi L s) e^{sT}/2
    N=np.log(2*4*np.pi*lam*s*(lam/l)**4)
    print(f"Johnston massive, {nm}: rms e-folds in {2/s/c:.3g} s; blurred over one Compton length noise=signal after {N/s/c:.3g} s")
def bound(f):
    lo,hi=1e-19,1e-9
    for _ in range(200):
        mid=(lo*hi)**.5
        if f(mid)>0: lo=mid
        else: hi=mid
    return lo
S=lambda lk:sig*l*l/lk**3
print("L=5 member, age 13.8 Gyr. smallest nonlocality length lk allowed:")
print(f"  one rms e-fold in the age (old criterion)      {bound(lambda x:S(x)*c*T/2-1):.2e} m")
print(f"  finite age, pointwise noise=signal cosh(sT)=2   {bound(lambda x:S(x)*c*T-np.arccosh(2)):.2e} m")
for L in (1e-15,1e-6,1.,1e26):
    print(f"  blurred over {L:.0e} m, noise=signal             {bound(lambda x:S(x)*c*T-np.log(8*np.pi*(L/x)*(S(x)*x)*(x/l)**4/aL**2)):.2e} m")
x=3.5e-15; print("boost needed at lk=3.5e-15: step length c/sigma over lk =%.1e; distance from the light cone lk^2/(2 step) = %.1e m"%(1/S(x)/x,x*x*S(x)/2))
print("e-folding of rms at lk=1e-19 m: %.3g h; steps then %.2g m, boost %.2g"%(2/S(1e-19)/c/3600,1/S(1e-19),1/S(1e-19)/1e-19))
