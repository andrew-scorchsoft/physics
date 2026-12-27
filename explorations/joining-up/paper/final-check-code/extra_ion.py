"""Does the tuned filter ionise hydrogen too fast anywhere in its window?  Also: next-term braking at hbar/tau = 2e-4 eV."""
from sky_numbers import *
E=np.geomspace(13.6058,3000,45)
for t in (30,100,300,1e3,3e3,1e4,3e4):
    I=flux(tuned(t),E,max(200*t,5e3)); print(f"tuned hbar/tau={t:.0f} eV: ionises H at {4*np.pi*np.trapezoid(I*sigH(E)*E,np.log(E)):.2e}/s",flush=True)
tau=hb/2e-4; c=299792458.
for nm,R,Mm in (("14 km",14e3,1.34),("12 km",12e3,1.34)):
    M=Mm*1.989e30; r=np.linspace(0,R,4001); 
    for prof in ("1-x2","sin"):
        x=r/R; p=1-x*x if prof=="1-x2" else np.sinc(x); p=p*M/np.trapezoid(4*np.pi*r*r*p,r); I=np.trapezoid(4*np.pi*r*r*np.gradient(p,r)**2,r)/M
        # orbit 300 km/s (one star, relative to the pair's centre), drift 370 km/s in the plane: average rate of energy loss / orbital energy
        ph=np.linspace(0,2*np.pi,721)[:-1]; u=3.1e5*np.array([np.cos(ph),np.sin(ph)]); K=4*np.pi*6.674e-11/5*40*tau**3*I
        for dr in (3.7e5,0.): V=u+np.array([[dr],[0]]); a=-K*(V**2).sum(0)*V; Gam=-(a*u).sum(0).mean()/(3.1e5**2); print(f"   {nm} {prof} drift {dr:.0f}: drag rate {Gam:.1e}/s against the limit 6e-21; edge hbar/tau = {2e-4*(Gam/6e-21)**(1/3):.1e} eV")
