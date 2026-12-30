"""D263 role P. Can gain that supplies Einstein's frame dragging hide at low frequency?  Run: python3 p_gain_map.py  (seconds)
Medium answer to transverse momentum: chi = -(16 pi G/c^2k^2) W^2/(W^2-w^2), W=u k  (one sharp gain line, sum rule built in)."""
import numpy as np, sympy as sp
from scipy.integrate import quad, tplquad
G,hb,c,kB=6.6743e-11,1.054572e-34,2.99792458e8,1.380649e-23
w0=369e3; yr=3.156e7
def lam(u,om): return 2*np.pi*u/om

print("1. Checks on the sum rule and on the units")
W,g=1.7,0.05
print("   int Im chi/w dw over -(pi/2)chi(0): %.6f"%(quad(lambda x:g*W**2*x/((W**2-x**2)**2+g**2*x**2)/x,0,np.inf,points=None,limit=800)[0]/(np.pi/2)))
print("   coaxial spins from the same kernel: Einstein has parallel minus anti = 4 G S^2/c^2r^3")
x=sp.symbols('x1:4',real=True); r=sp.sqrt(sum(a*a for a in x)); val=sp.diff(1/r,x[2],2).subs({x[0]:0,x[1]:0,x[2]:1})
print("      energy = (G/c^2)(S1.d)(S2.d)(1/r) at r=1 on axis: %s  -> difference %s"%(val,2*val))

print("2. Quasi-static test: moving at w, chi changes by (k.w)^2/(u k)^2. Map to alpha_2.")
m,ct=sp.symbols('mu ct',real=True)
leg=lambda f,n: sp.integrate(sp.expand(f*sp.legendre(n,m)),(m,-1,1))*(2*n+1)/sp.Integer(2)
a4=-4*leg(m**2*(1-m**2),2)/leg(m**2,2)
print("   mass wind: alpha2_eff = %s (w/u)^2"%a4)
# spin term: E = (2 pi G S^2 w^2/(c^2u^2)) K <(1-nu^2) mu^2>, K=int g^2 d3k/(2pi)^3
ph,th=sp.symbols('phi theta',real=True)
nu=m; mu=m*sp.cos(th)+sp.sqrt(1-m**2)*sp.sin(th)*sp.cos(ph)
A=sp.simplify(sp.integrate(sp.integrate(sp.expand((1-nu**2)*mu**2),(ph,0,2*sp.pi)),(m,-1,1))/(4*sp.pi))
print("   angular average <(1-nu^2)mu^2> =",A)
rr=sp.symbols('r',positive=True); N=sp.integrate(4*sp.pi*rr**2*(1-rr**2),(rr,0,1)); K=sp.integrate(4*sp.pi*rr**2*(1-rr**2)**2,(rr,0,1))/N**2
coef=float(8*sp.pi/15*K); print("   K R^3 = %s ; tilt rate = %.3f G S/(c^2R^3) (w/u)^2 cos(theta)"%(K,coef))
# independent check of the same energy: brute numerical k integral for a uniform rigid sphere, two tilts
def gk(k): return 15*((3-k*k)*np.sin(k)-3*k*np.cos(k))/k**5 if k>1e-2 else 1-k*k/14
rad=quad(lambda k:k*k*gk(k)**2,0,60,limit=400)[0]/(2*np.pi)**3
def E(t):
    M,P=np.meshgrid(*[np.polynomial.legendre.leggauss(24)[0]]*2); w1=np.polynomial.legendre.leggauss(24)[1]; ww=np.outer(w1,w1); p=np.pi*(P+1)
    return (ww*(1-M**2)*(M*np.cos(t)+np.sqrt(1-M**2)*np.sin(t)*np.cos(p))**2).sum()*np.pi*rad
print("   check by quadrature: E(90deg)-E(0) = %.5f, formula %.5f"%(E(np.pi/2)-E(0),float(K)*2/15))
def a2_spin(I,R): return 2*coef*G*I/(c**2*R**3)
a_ns=a2_spin(1e38,1.2e4); Ms,Rs=1.989e30,6.957e8; a_sun=a2_spin(0.07*Ms*Rs**2,Rs)
print("   pulsar (I=1e38, R=12 km): alpha2_eff = %.3f (c/u)^2 ; Sun: spin %.1e, mass wind %.1e (c/u)^2"%(a_ns,a_sun,float(a4)*(w0/c)**2))
for l in (1.6e-9,2.5e-8): print("   pulsar limit %.1e -> u > %.0f c"%(l,(a_ns/l)**.5))
print("   Sun limit 2.4e-7 -> u > %.1f c"%(abs(a_sun+float(a4)*(w0/c)**2)/2.4e-7)**.5)
print("   lunar ranging alpha2 5e-5 -> u > %.2f c; LARES 2 at 2e-3 (w^2/3u^2) -> u > %.3f c"%((-float(a4)/5e-5)**.5*w0/c,(1/(3*2e-3))**.5*w0/c))

print("3. Radiation: gain in the drag channel gives back (c/u)^3 of Einstein's quadrupole power (drag channel only)")
print("   Double Pulsar 1.3e-4 -> u > %.1f c at wavelength %.1e m"%((1/1.3e-4)**(1/3),lam((1/1.3e-4)**(1/3)*c,2*2*np.pi/8834.5)))
P=32/5*G**4/c**5*(5.972e24*Ms)**2*(Ms)/(1.496e11)**5; Eorb=G*Ms*5.972e24/(2*1.496e11)
print("   Earth's orbit: quadrupole power %.0f W; gain e-folds the orbit in the Solar System's age only if u < %.1e c"%(P,(P*4.5e9*yr/Eorb)**(1/3)))

print("4. Doppler: if u<w every moving body sits in the gain band and is pushed along")
M,R,u=5.972e24,6.371e6,0.5*w0
Pc=2*G*M**2*u**2*w0*(1-(u/w0)**2)/c**2*(2/R)**2
print("   Earth, u=w/2, k up to 2/R: %.0e W; its whole orbital energy in %.1f yr"%(Pc,Eorb/Pc/yr))

print("5. Tail of the gain at low frequency: Im chi = chi(0) w tau gives ANTI-friction, a = (32pi/15) G rho tau w^3/c^2")
for n,rho,Rb,al in (("millisecond pulsar",1.4*Ms/(4/3*np.pi*1.2e4**3),1.2e4,c*2.5e-20/5e-3),("Earth against Sun, 4.5 Gyr, 30 km/s",5514.,6.371e6,3e4/(4.5e9*yr))):
    tau=al/(32*np.pi/15*G*rho*w0**3/c**2); k=2.5/Rb
    print("   %s: a<%.0e m/s^2 -> tau<%.1e s ; 1/(ck)=%.1e s -> (u/c)*Q > %.0e"%(n,al,tau,1/(c*k),1/(c*k*tau)))

print("6. Least noise of the drag field: h_c = sqrt((8/pi) G hbar w^2/(c^4 u)) = 1.6 (w t_Planck) sqrt(c/u)")
for n,f,h in (("LIGO 100 Hz, 1e-23/rtHz (round)",100,1e-22),("LISA Pathfinder 2 mHz, 1.7 fm/s^2/rtHz",2e-3,1.7e-15*(2e-3)**.5/(2*np.pi*2e-3*c)),("Pulsar timing 1/yr, 2.4e-15",1/yr,2.4e-15)):
    om=2*np.pi*f; h0=(8/np.pi*G*hb*om**2/c**5)**.5
    print("   %-40s least h=%.0e, seen < %.0e: allowed quanta per mode %.0e (300 K would be %.0e); u > %.0e c"%(n,h0,h,(h/h0)**2,kB*300/(hb*om),(h0/h)**2))

print("7. Atoms and nuclei (only if Einstein's drag is demanded at such short range; independent noise in each channel)")
print("   xenon, 1e6 against 16 per t yr keV at 26 keV (I-OUTSIDER): u > %.0f c, wavelength %.0e m"%((1e6/16)**(1/3),lam((1e6/16)**(1/3)*c,26e3*1.602e-19/hb)))
# 12C 0+ -> 2+ 4.44 MeV: graviton/photon E2 ratio = 4 G m^2/(e^2/4 pi eps0), m = 2 m_p per proton charge (isoscalar)
rat=4*G*(2*1.6726e-27)**2/(1.602e-19**2*8.98755e9); Gam=np.log(2)/45e-15*rat*5   # half-life 45 fs, ENSDF; 5 = spin states going up
n12=9*6.022e23/120.2*1e8; per=Gam*n12*86400
print("   12C 4.44 MeV: ratio %.1e, excitation %.1e /s per nucleus at u=c, %.1e per day per 100 t against 0.22 seen: u > %.0e c, wavelength %.0e m"%(rat,Gam,per,(per/.22)**(1/3),lam((per/.22)**(1/3)*c,4.44e6*1.602e-19/hb)))

print("8. Stability with matter: W^2 -> W^2 (1 - 16 pi G rho/(c^2k^2)); viscous matter adds growth 8 pi G eta/c^2")
rho=1.4*Ms/(4/3*np.pi*1.2e4**3)
print("   neutron star: 16 pi G rho/(c^2 k^2) at k=4.49/R: %.2f (<1 stable)"%(16*np.pi*G*rho*1.2e4**2/(c*4.49)**2))
H=67.4*1e3/3.0857e22; Om=0.315
print("   cosmic matter: wavelengths over %.1e m grow at sqrt(6 Om) H u/c: e-fold %.1e yr at u=5500c, %.1e yr at u=c"%(2*np.pi*c/((6*Om)**.5*H),1/((6*Om)**.5*H*5500)/yr,1/((6*Om)**.5*H)/yr))
print("   viscosity 1e18 Pa s in a neutron star: %.0e /s, times crossing time R/c: %.0e"%(8*np.pi*G*1e18/c**2,8*np.pi*G*1e18/c**2*1.2e4/c))
