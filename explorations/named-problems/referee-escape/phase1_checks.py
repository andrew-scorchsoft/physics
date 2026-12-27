# Phase 1 checks: averages of link kernels, claim 8 arithmetic, claim 5(b) bound and 5(c) by simulation.
import numpy as np, mpmath as mp
mp.mp.dps=20
C=mp.exp(mp.euler)/2
print("2D link transform z->0: C(exp(e^z E1(z))-1)*2z :",[mp.nstr(C*(mp.exp(mp.exp(z)*mp.e1(z))-1)*2*z,8) for z in (mp.mpf('1e-2'),mp.mpf('1e-4'),mp.mpf('1e-6'))])
print("critical m =",mp.sqrt(1/C))
for z in ('1e-2','1e-3','1e-4'):
    z=mp.mpf(z);print("  z=",z," average response at m_c, over C:",mp.nstr(1-mp.exp(-mp.exp(z)*mp.e1(z)),8),"vs massive pole 1/(2z+1/C)/C=",mp.nstr(1/(2*z*C+1),8))
# claim 8
me=9.1093837e-31*2.99792458e8/1.054571817e-34; lp=1.616255e-35
c2=1/(24*np.pi**2)     # link kernel squared / sqrt(rho)^2
# A^2 = V^2/rho * rho/(24pi^2) * int d^3x/(2r) int_0^inf ds exp(-rho pi s^2/24)  (weight h^2=E k^2)
I=0.5*np.sqrt(24)*lp**2   # int ds exp(-rho pi s^2/24)
for name,geo in (("ball radius 1 m",np.pi),("cube side 1 m (centre)",0.5*2.380077)):
    print("A^2",name,me**4*c2*I*geo)
# q in the same set-up: h=sqrt(E k^2)
I1=0.5*np.sqrt(48)*lp**2
for name,geo in (("ball radius 1 m",np.pi),("ball radius 1 Compton/(2pi)",np.pi/me**2)):
    print("q  ",name,me**2*(1/(2*np.pi*np.sqrt(6)))/lp**2*I1*geo)
