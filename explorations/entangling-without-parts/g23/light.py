"""Light from the vacuum in a classical-record theory (G23 Thm 3): independent route.
1. s^2/8pi from an explicit photon-pair sum. 2. the '0.7 MeV' cut-off. 3. total numbers.
Rate density per volume, time, d^4P/(2pi)^4: G s (hbar=c=1), for sqrt(s)<m0 and pair energy<Emax."""
import numpy as np
hbarc=1.973269804e-7 # eV m
GeV=1/(1.220890e28)**2 # G in eV^-2
hbar=6.582119569e-16; c=2.99792458e8; Mpc=3.0857e22
# 1. T_ij=-(E_iE_j+B_iB_j)+.. ; <k1 e1,k2 e2|T_ij|0>: build F from two photons numerically, sum over pols
s=1.; w=.5; k1=np.array([0,0,w]);k2=-k1
tot=np.zeros((3,3))+0j; size=0
for e1 in np.eye(3)[:2]:
    for e2 in np.eye(3)[:2]:
        E1=1j*w*e1;B1=1j*np.cross(k1,e1);E2=1j*w*e2;B2=1j*np.cross(k2,e2)
        T=-(np.outer(E1,E2)+np.outer(E2,E1)+np.outer(B1,B2)+np.outer(B2,B1))+np.eye(3)*(E1@E2+B1@B2)
        size+=np.sum(abs(T)**2)
print("sum over polarisations |T_ij|^2 / s^2 =",size.round(6),"(paper: 2); times 1/8pi * 1/2 = s^2/8pi")
# 2. spectrum. Pair with (E,k,s): photons flat in energy between (E-k)/2 and (E+k)/2.
H0=67.7e3/Mpc; Om=.31
def sky(m0,Emax,zmax=1.,form=100*Mpc):
    """returns photon energies (eV) and E^2 dN/dE dA dt dOmega  (eV /cm2 s sr)"""
    ew=np.geomspace(1e-3,3*Emax,500)
    S=np.linspace(0,m0*m0,60)[1:]-m0*m0/118 ; dS=m0*m0/59
    src=np.zeros_like(ew) # photons per vol time energy (natural units eV^3... per eV)
    for si in S:
        E=np.geomspace(np.sqrt(si)*1.0001,Emax,1500); k=np.sqrt(E*E-si)
        ok=(E/si*hbarc<form)                          # formation length E/s
        rate=GeV*si*0.5*dS*4*np.pi*k/(2*np.pi)**4*ok   # d^4P = ds/2 d^3k/E, d^3k=4pi k E dE
        for j,x in enumerate(ew):
            m=(x>=(E-k)/2)&(x<=(E+k)/2); src[j]+=np.trapezoid(np.where(m,2*rate/k,0),E)
    # observed: I(E)=c/4pi int dz/H src(E(1+z))   (comoving source density const per proper vol -> /(1+z)^3)
    z=np.linspace(0,zmax,41); I=np.zeros_like(ew)
    y=[np.interp(ew*(1+q),ew,src,right=0)/(1+q)**3/(H0*np.sqrt(Om*(1+q)**3+1-Om)) for q in z]
    I=np.trapezoid(np.array(y),z,axis=0)*c/(4*np.pi)
    conv=1/hbarc**3/hbar # src: (eV^4 per eV) -> per m3 per s per eV
    return ew,ew**2*I*conv*1e-4
def gruber(e):  # keV -> keV/cm2 s sr... HEAO fit (astro-ph/9903492): keV/(keV cm2 s sr)*  ; returns E^2 dN/dE eV/cm2 s sr
    k=e/1e3
    I=np.where(k<60,7.877*k**-.29*np.exp(-k/41.13),.0259*(k/60)**-5.5+.504*(k/60)**-1.58+.0288*(k/60)**-1.05)
    return I*k*1e3
if __name__=="__main__":
    for L in (40e-6,52e-6):
        m0=hbarc/L; lo,hi=1e5,1e8
        for _ in range(22):
            mid=np.sqrt(lo*hi); e,I=sky(m0,mid); w=(e>3e3)&(e<1e8)
            if np.max(I[w]/gruber(e[w]))>1: hi=mid
            else: lo=mid
        print("Einstein's response on light to %.0f um: m0=%.2f meV, sky fails above pair energy %.2f MeV, boost %.1e"%(L*1e6,m0*1e3,mid/1e6,mid/m0))
    # 3. if nothing cuts it off except formation within 100 Mpc / age of universe
    m0=hbarc/52e-6
    for E in (1e6,1e9,1e12): 
        n=GeV*m0**6/3/(2*(2*np.pi)**4)*2*np.pi*(E/m0)**2
        u=GeV*m0**6/3/(2*(2*np.pi)**4)*4*np.pi*(E/m0)**2*E/3
        print("cut at %.0e eV: pairs per m^3 per Gyr %.2e ; energy injected per Hubble time / critical density %.2e"%(E,n/hbarc**3/hbar*3.156e16,u/hbarc**3/hbar*4.4e17/ (4.8e9)))
