"""Does a ground-state hydrogen atom see every lightlike (and small timelike) kick? Long-wave limit: int T^ij = -(1/2) w^2 I^ij,
I^ij = mu r^i r^j. All six parts are seen iff the s-wave and d-wave radial integrals of r^2 from 1s are non-zero.
Also: how long an atom lasts in the bath c*delta(P^2) with N gravitons in every mode."""
import mpmath as mp
mp.mp.dps=25
def R(eps,l):           # energy-normalised Coulomb wave, atomic units, eps=k^2/2; analytic
    k=mp.sqrt(2*eps); eta=-1/k
    return lambda r: mp.sqrt(2/(mp.pi*k))*mp.coulombf(l,eta,k*r)/r
def I(eps,l): 
    f=R(eps,l); return mp.quad(lambda r:r**4*2*mp.e**(-r)*f(r),[0,2,5,10,20,45])
def I2(eps,l):          # second method: plain integration of the radial equation, RK4, matched to the energy-normalised amplitude
    import numpy as np
    k2=2*float(eps); h=1e-3; r=1e-4; u=r**(l+1)*(1-r/(l+1)); v=(l+1)*r**l-(l+2)*r**(l+1)/(l+1); tot=0
    g=lambda r,u:(l*(l+1)/r**2-2/r-k2)*u
    rs=[];us=[];vs=[]
    while r<60:
        rs.append(r);us.append(u);vs.append(v)
        a1,b1=v,g(r,u);a2,b2=v+h/2*b1,g(r+h/2,u+h/2*a1);a3,b3=v+h/2*b2,g(r+h/2,u+h/2*a2);a4,b4=v+h*b3,g(r+h,u+h*a3)
        u+=h/6*(a1+2*a2+2*a3+a4);v+=h/6*(b1+2*b2+2*b3+b4);r+=h
    rs,us,vs=map(np.array,(rs,us,vs)); kl=np.sqrt(k2+2/rs[-1]-l*(l+1)/rs[-1]**2)
    # WKB amplitude with first derivative correction of kl
    kp=(-2/rs[-1]**2+2*l*(l+1)/rs[-1]**3)/(2*kl); w=us[-1]*np.sqrt(kl); z=(vs[-1]+us[-1]*kp/(2*kl))/np.sqrt(kl)
    A=np.hypot(w,z); return abs(np.trapezoid(rs**3*2*np.exp(-rs)*us,rs))*np.sqrt(2/np.pi)/A
print("eps(Hartree)   <eps s|r^2|1s>   <eps d|r^2|1s>   (second method)")
for e in [0.001,0.05,0.5,2,10]:
    e=mp.mpf(e); print(mp.nstr(e,4).rjust(8),*[mp.nstr(I(e,l),7).rjust(16) for l in(0,2)],"   ",*["%.5f"%I2(e,l) for l in(0,2)])
sg=[mp.sign(I(mp.mpf(10)**x,l)) for l in (0,2) for x in [-3,-2,-1.5,-1,-.5,0,.5,1,1.5]]; print("signs on eps=1e-3..30 (s then d):",[int(x) for x in sg])
# rates. Gamma = (2G/5c^5) w^5 |Q|^2, Q_ij traceless. For s<->d: |Q|^2 summed over d substates = mu^2 (2/3) R^2 (from sum_m |<2m|n_i n_j|00>|^2 = 2/3)
G=mp.mpf('6.6743e-11');hbar=mp.mpf('1.054571817e-34');c=mp.mpf(299792458);me=mp.mpf('9.1093837e-31');a0=mp.mpf('5.29177211e-11');Eh=mp.mpf('4.35974472e-18');yr=mp.mpf('3.156e7')
# hbar enters through Q^2 -> matrix elements: Gamma = 2G w^5 |Q|^2/(5 hbar c^5)
r31=mp.quad(lambda r:r**4*2*mp.e**(-r)*(4/(81*mp.sqrt(30)))*r**2*mp.e**(-r/3),[0,10,40,90])
w=Eh*(mp.mpf(1)/2-mp.mpf(1)/18)/hbar
print("3d->1s by graviton emission: %s per s"%mp.nstr(2*G*w**5/(5*hbar*c**5)*me**2*a0**4*(mp.mpf(2)/3)*r31**2/5,4))
import numpy as np
es=np.array([.001,.1,.25,.5,1,2,4]); I2d=[I2(e,2) for e in es]
fs=[float(2*G*((mp.mpf(e)+mp.mpf(1)/2)*Eh/hbar)**5/(5*hbar*c**5)*me**2*a0**4*(mp.mpf(2)/3))*x*x for e,x in zip(es,I2d)]
for top in(0.25,0.5,1,2,4):
    m=es<=top; print("ionisation of 1s, one graviton in every mode up to %4.1f eV: %.1e per s"%((top+.5)*27.2114,np.trapezoid(np.array(fs)[m],es[m])))
