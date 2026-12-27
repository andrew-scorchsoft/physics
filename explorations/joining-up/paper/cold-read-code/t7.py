# slow-sound filter (16): order-G glow vs sky, full 2D integral over (s,E); light photon spectrum uniform in 0..E
import numpy as np
hb=6.582e-16;hc=197.327e-9;G=(1.2209e28)**-2;Mpc=3.0857e24
def I(E): return np.where(E<60,7.877*E**-.29*np.exp(-E/41.13),.0259*(E/60)**-5.5+.504*(E/60)**-1.58+.0288*(E/60)**-1.05)
def glow(a,cs,path=2000):
    A=a/hc;E=np.geomspace(1e-2,1e6,900);x=np.geomspace(1e-14,1,900)  # x=s/E^2, k=E sqrt(1-x)
    EE,X=np.meshgrid(E,x,indexing='ij');k=EE*np.sqrt(1-X)
    g=((1-1j*A*np.sqrt(EE**2/cs**2-k**2))*(1-1j*A*EE*np.sqrt(X)))**-8
    f=np.abs(g)+g.imag;s=X*EE**2
    # d4P/(2pi)^4 = 4pi k^2 dk dE/(2pi)^4 ; k dk = ds/2 -> 2pi k ds dE/(2pi)^4
    y=G*s*f*2*np.pi*k/(2*np.pi)**4*EE**2*X
    nE=np.trapezoid(y,np.log(x),axis=1) # pairs per vol time dE
    ph=2*nE/E;cum=np.concatenate([np.cumsum((.5*(ph[1:]+ph[:-1])*np.diff(E))[::-1])[::-1],[0]])
    conv=(1/197.327e-7)**3/hb*path*Mpc/(4*np.pi)
    return E,E**2*cum*conv/1e3 # E^2 dN/dE keV/cm2/s/sr
E,F=glow(.65e-9,.1);i=F.argmax();print('peak at eV',E[i],'E2N keV/cm2/s/sr',F[i])
for e0 in(1,10,100,300,1e3,3e3,1e4):print(e0,np.interp(e0,E,F),'sky(XRB fit >3keV)',e0/1e3*I(np.array(e0/1e3)) if e0>=3e3 else '')
# |g|<=1 and reality
rng=np.random.default_rng(0);w=rng.normal(size=100000)*3;k=abs(rng.normal(size=100000)*3)
def Z(c):
    q=k*k-(w/c)**2;return np.where(q>=0,np.sqrt(abs(q)),-1j*np.sign(w)*np.sqrt(abs(q)))
g=((1+Z(.1))*(1+Z(1.)))**-8;print('max|g|',abs(g).max(),'max|Im g| for w<cs k',abs(g.imag[abs(w)<.1*k]).max())
print('32a/pi r',32*.65e-9/np.pi/1e-3)
# (17) box: g=1 (ordinary quantum gravity) gives LHS=0 and Im g=0 with a dark vacuum.
