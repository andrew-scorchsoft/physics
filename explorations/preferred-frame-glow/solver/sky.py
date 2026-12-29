"""How bright, and what cut-off passes? Model C (eq C8), photons, pair energy w<Lam in the cosmic frame.
Spectra are the Monte Carlo histograms saved by rates.py. eV units."""
import numpy as np, sys, os
from rates import coeffs, grid
from scipy.optimize import brentq, minimize_scalar
pi=np.pi; d=os.path.dirname(os.path.abspath(__file__)); H=np.load(d+"/spec_c1_0.01.npy")
G=1/(1.22089e28)**2; kap=8*pi*G; hb=6.58212e-16; hc=1.973270e-5; H0=70/3.0857e19; Om=.3
Vt=1/(hc**3*hb)                      # eV^4 -> cm^-3 s^-1
A=1/3.3e-67                          # smallest alpha the authors allow (LVK, 95%)
def look(zmax,f):                    # integral dt f(a), s, trapezoid in z
    z=np.linspace(0,zmax,400); E=np.sqrt(Om*(1+z)**3+1-Om); return np.trapezoid(f(1/(1+z))/((1+z)*H0*E),z)
xb=(np.arange(20)+.5)/20
def spec(E,Lam,al,mode):             # photons per eV^4 per eV (rate density per unit photon energy)
    x=E/Lam
    g=lambda j:np.interp(x,xb,H[j]*20,left=0,right=0)*(x<1)
    if mode=='floor': return kap*Lam**5*g(2)
    return Lam**3/al*g(0)+(kap**2*al/4)*Lam**7*g(1)/1.0     # H computed with alpha=1, kap=2 => kap^2 alpha/4=1
def nuInu(E,Lam,al,mode,zmax=1):     # nW/m^2/sr
    z=np.linspace(0,zmax,200); a=1/(1+z); Ez=np.sqrt(Om*(1+z)**3+1-Om)
    n=np.trapezoid(a**3*spec(E/a,Lam,al,mode)/a/((1+z)*H0*Ez),z)*Vt      # photons cm^-3 eV^-1 today
    return 2.99792e10/(4*pi)*E*E*n*1.602177e-19*1e4*1e9
def gamma_HI(Lam,al,mode):           # per s, light made within z=0.1 only
    E=np.linspace(13.6,max(Lam,13.7),300); t=look(.1,lambda a:a**3)
    return np.trapezoid(spec(E,Lam,al,mode)*Vt*t*2.99792e10*6.3e-18*(E/13.6)**-3.,E)
SKY=100.; GAM=2e-13     # nW/m^2/sr over 0.1-13.6 eV (about twice CIBER's highest), twice Shull et al.
def excess(Lam,al,mode,sky=1.):
    E=np.geomspace(.1,13.6,120); return max(max(nuInu(e,Lam,al,mode) for e in E)/SKY, gamma_HI(Lam,al,mode)/GAM if Lam>13.7 else 0)/sky
def Lmax(al,mode,sky=1.): return np.exp(brentq(lambda l:np.log(excess(np.exp(l),al,mode,sky)+1e-300),np.log(.2),np.log(1e4)))
if __name__=="__main__":
    a4,b8=coeffs(0.); print(f"closed form, c1->0: rate = {a4:.3e} Lam^4/alpha + {b8:.3e} (kap^2 alpha/4) Lam^8 ; floor {8*pi*(1/(8*pi))*4*pi*(2/15)/6/(2*pi)**4:.3e} G Lam^6")
    print("noise and decoherence are equal at 1/sqrt(s) =",f"{hc/np.sqrt(2/(kap*A))/100:.2f} m for alpha={A:.2e}")
    for Lam in (3.8e-3,1.,1e3,1e6,1e9):
        R=(a4*Lam**4/A+b8*kap**2*A/4*Lam**8)*Vt; P=(a4*.8*Lam**5/A+b8*8/9*kap**2*A/4*Lam**9)*Vt*1.602e-19*1e6
        fl=4*pi*(2/15)/6/(2*pi)**4*G*Lam**6*Vt
        print(f"  Lam={Lam:.1e} eV, alpha=LVK limit: {R:.2e} photon pairs/cm3/s, {P:.2e} W/m3 ; least possible {fl:.2e} pairs/cm3/s")
    for Lam in (3e6,1e7):
        x=[grid('C',1.,.1,0.,0*1e-9,'dirac',.51099895e6/Lam)*Lam**4/A, grid('C',1.,.1,0.,2.,'dirac',.51099895e6/Lam)*kap**2*A/4*Lam**8]
        print(f"  electrons, Lam={Lam:.0e} eV: {sum(x)*Vt:.2e} e+e- pairs/cm3/s")
    print("largest Lam that passes the sky:")
    for name,al in (("alpha at LVK limit",A),("alpha=1e68",1e68),("alpha=4e71 (their coherence end)",4e71)):
        print(f"  {name}: {Lmax(al,'x'):.2f} eV ; sky 10x brighter {Lmax(al,'x',10):.2f} ; 10x darker {Lmax(al,'x',.1):.2f}")
    m=minimize_scalar(lambda la:-Lmax(10**la,'x'),bounds=(48,68),method='bounded'); print(f"  alpha free, best: alpha=1e{m.x:.1f}, Lam={-m.fun:.1f} eV (1/alpha is then {10**(66.48-m.x):.1e} x the LVK limit)")
    print(f"  least noise at every P, Einstein response: {Lmax(1,'floor'):.1f} eV ; 10x brighter {Lmax(1,'floor',10):.1f} ; 10x darker {Lmax(1,'floor',.1):.1f}")
    print("1/alpha needed for the sky to pass, against the LVK limit 3.3e-67:")
    for Lam in (1.,1.5,3.,10.):
        print(f"  Lam={Lam}: 1/alpha > {excess(Lam,A,'x')/A:.1e}")
