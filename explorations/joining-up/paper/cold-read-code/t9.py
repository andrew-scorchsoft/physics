# (16) glow with redshift z<1 and exact photon energy distribution, vs soft X-ray sky (sky values from memory; UNIT NOTE 1 nW/m2/sr = 624 keV/cm2/s/sr)
import numpy as np
hb=6.582e-16;hc=197.327e-9;G=(1.2209e28)**-2;Mpc=3.0857e24
def emis(a,cs,om):
    A=a/hc;E=np.geomspace(om*1.0001,om*300,1500);out=[]
    u=np.linspace(1e-6,1-1e-6,1500);EE,U=np.meshgrid(E,u,indexing='ij')
    # photon om allowed if (E-k)/2<om<(E+k)/2, density 1/k ; 2 photons
    lo=np.abs(2*om-EE);k=lo+(EE-lo)*U
    g=((1-1j*A*np.sqrt(EE**2/cs**2-k**2))*(1-1j*A*np.sqrt(EE**2-k**2)))**-8
    y=G*(EE**2-k**2)*(abs(g)+g.imag)*4*np.pi*k**2/(2*np.pi)**4*2/k*(EE-lo)
    return np.trapezoid(np.trapezoid(y,u,axis=1),E) # photons/(vol time dE), eV^3
def sky(a,cs,e0,zmax=1):
    z=(np.arange(20)+.5)/20*zmax;l=299792/70*Mpc*zmax/20/np.sqrt(.3*(1+z)**3+.7)
    return e0**2*sum(emis(a,cs,e0*(1+zz))*ll for zz,ll in zip(z,l))*(1/197.327e-7)**3/hb/4/np.pi/1e3
for a in(.65e-9,1e-9):
    print('a',a,{e:float('%.3g'%sky(a,.1,e)) for e in(3,8,30,100,250,500,750,1000)},'keV/cm2/s/sr; in nW/m2/sr at 8 eV',sky(a,.1,8)/624)
