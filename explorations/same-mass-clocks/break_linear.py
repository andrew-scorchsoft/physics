"""D259 break: linear-medium countermodels to 'stable medium => wrong-sign frame dragging'.
E = -1/2 sum_k j_i* chi_ij(k) j_j, chi >= 0. Sign convention: +1 = the claim's sign, -1 = Einstein's sign.
(1) anisotropic stiffness; (2) curl coupling (contact escape made explicit and local); numbers in SI."""
import numpy as np
from scipy.integrate import quad

print("1. Anisotropic medium: E = 1/2[(dx A)^2+(dz A)^2+s(dy A)^2] - j.A,  s>0. Spin axis z, polar orbit in xz plane")
# G = 1/(4 pi sqrt(s) sqrt(x^2+z^2+y^2/s)); omega_z ~ -(dx^2+dy^2)G ; orbit average / isotropic value
def gpb(s):
    f=lambda t:-( (3*np.cos(t)**2-1)/np.sqrt(s) - 1/s**1.5 )
    val=quad(f,0,2*np.pi)[0]/(2*np.pi)
    return val/0.5
for s in (0.5,1,2,3,6,12): print(f"   s={s:5}: GP-B east-west drift / isotropic = {gpb(s):+.4f}   closed form {(-1/np.sqrt(s)+2/s**1.5):+.4f}")

def node(s,inc,axis,n=48,m=240):
    """node-averaged d/d(cos i) of  -loop A.dl, A = curl(J G z), relative to s=1"""
    def E(inc,s):
        t=2*np.pi*np.arange(m)/m; N=np.pi*2*(np.arange(n)+.5)/n
        t,N=np.meshgrid(t,N)
        c,q=np.cos(inc),np.sin(inc)
        x=np.cos(N)*np.cos(t)-np.sin(N)*np.sin(t)*c; y=np.sin(N)*np.cos(t)+np.cos(N)*np.sin(t)*c; z=np.sin(t)*q
        dx=-np.cos(N)*np.sin(t)-np.sin(N)*np.cos(t)*c; dy=-np.sin(N)*np.sin(t)+np.cos(N)*np.cos(t)*c
        w=dict(x=(s,1,1),y=(1,s,1),z=(1,1,s))[axis]
        a,b,e=[1/u for u in w]
        R=np.sqrt(a*x*x+b*y*y+e*z*z); pre=1/np.sqrt(s)
        # curl(z G) = (dG/dy, -dG/dx, 0)
        Ax=-pre*b*y/R**3; Ay=pre*a*x/R**3
        return -(Ax*dx+Ay*dy).mean()
    h=1e-4
    d=lambda s:(E(inc+h,s)-E(inc-h,s))/(-2*h*np.sin(inc))
    return d(s)/d(1.0)
for s in (1,3,6,12):
    print(f"   s={s:3}: node rate/isotropic, node-averaged: "+", ".join(f"{n} {node(s,np.radians(i),'y'):+.3f}" for n,i in (("LAGEOS",109.84),("LAGEOS2",52.64),("LARES",69.5))))

print("2. FFT check of (1) and the curl-coupled medium. Two Gaussian spinning balls, spins along z")
n=144; L=48.; k=2*np.pi*np.fft.fftfreq(n,L/n); KX,KY,KZ=np.meshgrid(k,k,k,indexing='ij'); K2=KX**2+KY**2+KZ**2
x=np.fft.fftfreq(n,1/L)
def orbit_avg(chi,r=5.,w=0.6,M=16):
    """double spin difference of E, polar-orbit average, blobs of width w"""
    F=np.exp(-K2*w*w)*(KX**2+KY**2)*chi     # (k x z)^2 chi, source and probe smearing
    tot=0
    for t in 2*np.pi*(np.arange(M)+.5)/M:
        X,Z=r*np.cos(t),r*np.sin(t)
        tot+=(F*np.cos(KX*X+KZ*Z)).sum()/L**3
    return -tot/M      # E_int; claim sign: E_int = -(positive)
K2s=np.where(K2==0,1,K2)
iso=orbit_avg(np.where(K2==0,0,1/K2s))
for s in (3,6):
    d=KX**2+KZ**2+s*KY**2; d=np.where(d==0,1,d)
    print(f"   s={s}: E_int/isotropic = {orbit_avg(np.where(K2==0,0,1/d))/iso:+.3f}  (periodic box, so only approximate)")
for m in (0.1,0.2):
    chi=K2/(K2+m*m)
    mine=orbit_avg(chi)/(m*m*iso)
    u=m*5.; exact=-(1+u-u*u)*np.exp(-u)
    print(f"   curl coupling, range 1/m={1/m}, r=5: chi min {chi.min():.2f} >=0 ; E_int/(m^2 isotropic) = {mine:+.3f}, exact infinite space {exact:+.3f}")

print("3. Size of the contact term needed: chi_T = C - c/(k^2+m^2) >= 0 => C >= c/m^2, Einstein size c = 16 pi G/c^2")
G,c=6.674e-11,2.998e8
for name,Lr in (("1/m = 1.2e7 m (LARES/LAGEOS/GP-B)",1.2e7),("1/m = 3.8e8 m (Moon)",3.844e8),("1/m = 1.5e11 m",1.496e11)):
    C=16*np.pi*G*Lr**2/c**2
    print(f"   {name}: inertia shift C*rho at rho=5500: {C*5500:.1e}; Pt/Rh (2.0e4) minus Ti (4.4e3): eta ~ {C*1.55e4:.1e} against MICROSCOPE 1e-15 level")
