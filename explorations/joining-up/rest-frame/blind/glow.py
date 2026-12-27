"""Part (d): cumulative glow vs observed X/gamma background. Natural units (eV) then cgs."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
hc=1.973269804e-5 # eV cm
hb=6.582119569e-16;G=1/(1.220890e28)**2;c=2.99792458e10
H0=67.4*1e5/3.0857e24;Om=.315;OL=1-Om
U=1/hc**3/hb      # eV^4 -> cm^-3 s^-1
def obs(E):  # E^2 I(E), eV/cm2/s/sr, E in eV. Gruber+99 to ~1 MeV, extended; Fermi IGRB >100 MeV
    k=E/1e3
    if k<60: r=k*7.877*k**-.29*np.exp(-k/41.13)
    else: r=k*(.0259*(k/60)**-5.5+.504*(k/60)**-1.58+.0288*(k/60)**-1.05)
    return r*1e3
def fermi(E): M=E/1e6; return M*M*.95e-7*(M/100)**-2.32*np.exp(-M/279e3)*1e6
def H(z): return H0*np.sqrt(Om*(1+z)**3+OL)
t0=quad(lambda z:1/((1+z)*H(z)),0,1000)[0]
print('G mu^4 check, t0=%.3e s, c t0=%.3e cm'%(t0,c*t0))
mu=hc/52e-4;print('mu=%.4e eV'%mu)
def eps(E,L): return G*mu**4*max(L-E,0)/(8*np.pi**3)     # dn/dt dV dE = 2 int_E dk/k dGam/dk
def I2(E,L,cosmo=True):                                    # E^2 I
    if not cosmo: return c*t0/(4*np.pi)*E*E*eps(E,L)*U
    zm=L/E-1
    return 0 if zm<=0 else c/(4*np.pi)*E*E*U*quad(lambda z:eps(E*(1+z),L)*(1+z)/(1+z)**3/((1+z)*H(z)),0,min(zm,50),limit=200)[0]
def Lmax(frac,cosmo=True,pref=1):
    def r(lL):
        L=10**lL;Es=np.geomspace(L/50,L*.999,150)
        return np.log(max(pref*I2(E,L,cosmo)/(frac*obs(E)) for E in Es))
    return 10**brentq(r,4,7.5)
print('(d1) Lambda_max [keV]:')
for f,co,p,n in((1,True,1,'full background, LCDM'),(1,False,1,'full background, static age t0'),(.1,True,1,'10% of background'),(3,True,1,'3x background'),(1,True,.5,'half the emission')):
    L=Lmax(f,co,p);print('   %-32s %.0f keV  (1/Lambda=%.2e m)'%(n,L/1e3,hc/L*1e-2))
L=Lmax(1);print('   Gamma at that Lambda = %.3e pairs/cm3/s ; formation length 2L/mu^2=%.1e m'%(G*mu**4*L**2/(32*np.pi**3)*U,2*L/mu**2*hc*1e-2))
print('   naive full Planck-range Lambda needed? Lambda/mu=%.1e'%(L/mu))
# (d2) exactly invariant: k<m^2 Lf/2
def mu_cas(Lf,u,tt=t0):          # energy density: G Lf^3 mu^10/(960 pi^3) * t = u (eV/cm3)
    return (u*hc**3*960*np.pi**3/(G*(Lf/hc)**3*(tt/hb)))**.1
print('(d2) invariant case, cascade ceiling: label, mu[eV], 1/mu[m], kmax[eV]')
IG=quad(lambda x:fermi(np.exp(x)),np.log(1e8),np.log(8.2e11))[0]*4*np.pi/c
print('   Fermi IGRB energy density %.2e eV/cm3'%IG)
Mpc=3.0857e24
for n,Lf in(('Hubble age',c*t0),('100 Mpc',100*Mpc),('10 Mpc',10*Mpc),('10 kpc',.01*Mpc)):
    for u in(IG,8.3e-8):
        m=mu_cas(Lf,u);print('   L=%-10s u=%.1e  %.2e  %7.1f  %.1e'%(n,u,m,hc/m*1e-2,m*m*Lf/hc/2))
al=1/137.036;d=44*np.pi**2/2025*al**2*(2.7255*8.617e-5/5.10999e5)**4
print('   CMB light-by-light n-1 = %.2e'%d)
# cap k<m/sqrt(2(n-1)):  energy rate G/(24 pi^3) int m^2 dm^2 k^3 = G/(24pi^3) (2(n-1))^-1.5 *2 mu^7/7
for u in(IG,8.3e-8):
    m=(u*hc**3*24*np.pi**3*3.5*(2*d)**1.5/(G*t0/hb))**(1/7)
    print('   refraction cap u=%.1e mu=%.2e eV 1/mu=%.1f m kmax=%.1e ; formation cap there %.1e'%(u,m,hc/m*1e-2,m/np.sqrt(2*d),m*m*c*t0/hc/2))
# direct photons only at 100 GeV (no cascades): eps=G/(4pi^3) int m^2 dm^2 (k_f-E)
E=1e11
def dirr(m,Lf=c*t0/hc):
    a=2*E/Lf
    if m*m<=a: return 0
    return c*t0/(4*np.pi)*E*E*U*G/(4*np.pi**3)*quad(lambda s:s*(s*Lf/2-E),a,m*m)[0]
m=10**brentq(lambda l:np.log(max(dirr(10**l),1e-99)/fermi(E)),-10.3,-6)
print('   direct photons at 100 GeV only: mu=%.2e eV 1/mu=%.0f m'%(m,hc/m*1e-2))
# at 52um in invariant case
print('   overshoot at 52um: energy density = %.1e eV/cm3'%(G*(c*t0/hc)**3*mu**10/(960*np.pi**3)*t0/hb/hc**3))
