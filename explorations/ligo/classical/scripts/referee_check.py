"""Independent referee check of claims 1-4 (written before opening the authors' scripts)."""
import numpy as np
from scipy.integrate import quad
G,c,pi=6.674e-11,2.998e8,np.pi
H0=67.9*1e3/3.0857e22; Om=0.31; Or=9.1e-5; OL=1-Om-Or
rc=3*H0**2/(8*pi*G)
E=lambda a:np.sqrt(Or/a**4+Om/a**3+OL)
q=lambda D,l:D*c**3/(48*pi**3*G*l**3)               # kg/m^3/s
I=lambda n,a:quad(lambda x:x**(n-1)/E(x),0,a,epsabs=0,limit=400)[0]/H0   # int a^n dt
D,l=1e-71,1e-3
wave=lambda D,l,a:q(D,l)*I(4,a)/a**4
dust=lambda D,l,a:q(D,l)*I(3,a)/a**3                # size of the matching phantom dust, one unit of Q
print('today Omega_gw %.2e'%(wave(D,l,1)/rc),' dust/wave today %.2f'%(dust(D,l,1)/wave(D,l,1)))
rg0=4.645e-31; rnu0=0.2271*rg0
a=1/1090.; print('recombination species %.0f'%(wave(D,l,a)*a**4/rnu0), 'dust/wave %.2f'%(dust(D,l,a)/wave(D,l,a)))
rr=3/(32*pi*G*200**2); f=0.2271/(1+3*.2271)          # nu share after e+e-
print('BBN species %.1e - %.1e'%(q(D,l)*200/3/(rr*f),q(D,l)*200/3/(rr*7/43)))
# LIGO: Omega(f) = D w^3/(12 pi^2 H0^3) * 2 H0 int a dt   (4H rho - H k d/dk)
w=2*pi*25; Ia=I(1,1)*H0
print('H0*int a dt %.3f'%Ia,' D_LIGO at Omega=1e-9: %.2e'%(1e-9*12*pi**2*(H0/w)**3/(2*Ia)))
for DD in (1.3e-73,1.7e-73,7e-72,1e-71,2.3e-67):
    print('D=%.1e  l for Omega=1: %.3g m, Omega=0.3: %.3g m, Omega=.05: %.3g m'%((DD,)+tuple(1e-3*(wave(DD,1e-3,1)/rc/o)**(1/3) for o in (1,.3,.05))))
# matter-wave floor.  Ref 2511.10738 footnote formula, and 2605.05375 rate 8 pi^2 G^2 (alpha-beta) int (Delta rho)^2
# Mass: 1.15e-24 kg is the footnote's number. 6910 u (Gerlich and others 2011) is 1.15e-23 kg.
def floor(M,N,d,tau):
    V=d**3; return 2*G**2*N**(2/3)*M**2*tau/(c**3*V), 16*pi**2*(G*M/c**2)**2*c*tau/V
u=1.6605e-27
for name,arg in (('Gerlich 2011, tau 0.1 s as quoted',(6910*u,430,2.7e-7,.1)),
                 ('Gerlich 2011, tau 3.6 ms (0.21 m at 58 m/s, from 1 pm wavelength)',(6910*u,430,2.7e-7,3.64e-3)),
                 ('sodium clusters 2507.21211, 172 kDa, 133 nm, 1.966 m at 160 m/s',(172e3*u,172e3/23,1.33e-7,1.966/160))):
    r=[2/3*x for x in floor(*arg)]
    print(name,': tensor floor %.1e (footnote), %.1e (2605 rate)'%tuple(r),' l (B, q=3.58): %.0f, %.0f m'%tuple(2.998e8/(67.4e3/3.0857e22)*(x/(18*pi**2*3.58))**(1/3) for x in r),
          ' Omega(25 Hz) %.1e, %.1e'%tuple(7.5e-10*x/2.27e-67 for x in r))
M,N,d,tau=1.15e-23,430,2.7e-7,0.1
for name,V in (('d^3',d**3),('d^2*1e-9',d*d*1e-9),('d^2*1e-15',d*d*1e-15),('N nuclei, position basis',N*4/3*pi*1e-45)):
    print('V=%s: footnote %.1e   2605 rate %.1e'%(name,2*G**2*N**(2/3)*M**2*tau/(c**3*V), 16*pi**2*(G*M/c**2)**2*c*tau/V))
v=370e3/c
for L in (30,42): print('4b,4c energy ratios %.1e  4c (k.v up to v/d) %.1e'%((L/d)**3,(L*v/d)**3))
