"""Second referee's own floor/ceiling calculation (written before opening the authors' scripts).
Every number comes from the source papers named beside it."""
import numpy as np
from scipy.integrate import quad
from scipy.special import sici, spherical_jn
G=6.674e-11;c=2.998e8;hb=1.0546e-34;h=2*np.pi*hb;u=1.6605e-27;me=9.109e-31;kB=1.381e-23
# 2507.21211: mass, speed, grating period, grating separation (SI sec 1), sodium density
M=172e3*u; v=160.; d=133e-9; L=0.983; rho=968.; mNa=22.99*u
R=(3*M/(4*np.pi*rho))**(1/3); V=M/rho; T=2*L/v
lam=h/(M*v); LT=d*d/lam; smax=d*L/LT
print(f"R={R*1e9:.2f} nm  T={T*1e3:.2f} ms  L_T={LT:.3f} m  max path separation={smax*1e9:.0f} nm")
# experiment's own 5% quantile: tau_m=2.84e15 s at hbar/sigma=10 nm (Methods, macroscopicity)
sig=hb/10e-9; tau=2.84e15
f=lambda x:1-sici(x)[0]/x if x>1e-6 else x*x/18
I=quad(lambda z:np.exp(-z*z/2)*spherical_jn(1,R*sig/hb*z)**2*f(d*sig*L/(hb*LT)*z),0,12)[0]
X=2*np.sqrt(2/np.pi)*(3*hb*M/(R*sig*me))**2*L/(v*tau)*I
print(f"allowed exponent (95%): {X:.3f}")
def ov_ball(s): x=s/R; return 1-0.75*x+x**3/16 if x<2 else 0.
avg=quad(lambda s:1-ov_ball(s),0,smax,points=[2*R])[0]/smax
print(f"mean of (1-overlap) over the flight, ball: {avg:.3f}")
# action: exp(-I), I=8 pi^2 G^2/c^3 (alpha-beta) int dt d3x (Delta rho)^2   (2605.05375v2 eq PQG-action + static dust)
K=8*np.pi**2*G**2/c**3
int2=lambda dens:2*M*dens           # separated branches: 2*int rho^2 = 2 M <rho>
rn=1.2e-15*23**(1/3); dn=mNa/(4/3*np.pi*rn**3)
def exponent_per_am(dens,a=1.):return K*int2(dens)*T*a   # per unit (alpha-beta)
H0=67.9e3/3.0857e22; w=2*np.pi*25
ceil=lambda Om:12*np.pi**2*Om*(H0/w)**3     # their eq tensorbound
cu,cl=ceil(7.5e-10),ceil(2.6e-10)           # 2608.23477 macros, spectral index 3
print(f"ceiling 1/alpha uniform {cu:.2e}  log-uniform {cl:.2e}")
# own ceiling: undamped source over cosmic history, d rho/dlnk = noise power * int a dt
Tint=quad(lambda a:1/np.sqrt(.3/a**3+.7+9e-5/a**4),0,1)[0]
print(f"own ceiling prefactor: 6pi^2/{Tint:.3f} = {6*np.pi**2/Tint/np.pi**2:.2f} pi^2 (theirs 12 pi^2); in de Sitter-like steady state int=1 ")
own=6/Tint/12
def th(T0): # 1D rms of Na: Debye model
    thD=150.;x=thD/T0
    D=quad(lambda t:t/(np.exp(t)-1),1e-9,x)[0]/x
    return np.sqrt(3*hb**2/(mNa*kB*thD)*(D/x+0.25))
s=th(80.); blur=mNa/(8*np.pi**1.5*s**3)
print(f"rms vibration {s*1e12:.1f} pm  effective density nuclei {dn:.2e}, blurred {blur:.2e}")
for name,dens,a in [("nuclei",dn,1.),("blurred nuclei",blur,1.),("smooth ball",rho,avg)]:
    for fac,fn in [(2/3,"beta->alpha/3"),(3/4,"beta=alpha/4"),(1.,"beta=0")]:
        fl=fac*exponent_per_am(dens,a)/X
        print(f"{name:15s} {fn:13s} floor on 1/alpha {fl:.2e} ceiling/floor uniform {cu/fl:.2e} (1/{fl/cu:.0f}), own ceiling {own*cu/fl:.2e}")
# 1 MDa, 25 m/s : same X
M2=1e6*u;T2=2*L/25;R2=(3*M2/(4*np.pi*rho))**(1/3);s2=h*L/(M2*25*d)
print(f"1 MDa: max sep {s2*1e9:.0f} nm R={R2*1e9:.1f}; gain in floor smooth {M2*T2/(M*T):.1f} (before overlap)")
# group's rules. tau=D2 c^3 V/(2 G^2 N^{2/3} M^2); need T/tau<=X
N=M/mNa
for nm,VV,Npow in [("2025 V=d^3 (footnote 2511.10738)",d**3,2/3),("2025, N^0",d**3,0),("2024 V=d*d*r",d*d*1e-15,2/3),("2022 V=(2R)^2 d, N^0",(2*R)**2*d,0),("2022 V N^1/3",(2*R)**2*d,1/3)]:
    fl=2*G**2*N**Npow*M**2*T/(c**3*VV*X)
    print(f"{nm:35s} floor D2 {fl:.2e}  ceiling/floor {cu/fl:.2e} log {cl/fl:.2e}; x4 if D2=scalar {4*cu/fl:.2e}")
flA=.75*K*2*M**2/d**3*T/X
print(f"action factors with V=d^3, no N factor: floor {flA:.2e} ratio {cu/flA:.1f} log {cl/flA:.1f}")
