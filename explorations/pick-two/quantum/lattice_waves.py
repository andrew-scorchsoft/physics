"""Free massless field on a cubic lattice with one time step per tick: how big is the frame-dependent term?"""
import numpy as np
from scipy.optimize import brentq
def speed(k,n,a=1.0,at=0.5):
    n=np.array(n)/np.linalg.norm(n)
    def om(k): return 2/at*np.arcsin(at/a*np.sqrt(np.sum(np.sin(k*n*a/2)**2)))
    e=k*1e-4; return (om(k+e)-om(k-e))/(2*e)
print("group speed minus 1, against -(k^2/8)(a^2 sum n^4 - at^2), a=1, at=1/2")
for n in ((1,0,0),(1,1,0),(1,1,1)):
    s=np.sum((np.array(n)/np.linalg.norm(n))**4)
    print(n,*("k=%.2f: %.3e vs %.3e;"%(k,speed(k,n)-1,-k*k/8*(s-.25)) for k in (.05,.2,.5)))
print("signed weights: one-dimensional second difference using 2m+1 points; error in the symbol at ka=0.3")
for m in (1,2,3,5):
    j=np.arange(1,m+1); A=np.array([[2*(x**(2*p)) for x in j] for p in range(1,m+1)],float); b=np.zeros(m); b[0]=2
    w=np.linalg.solve(A,b); k=.3; print("  m=%d weights %s relative error %.1e"%(m,np.round(w,4),abs((-2*np.sum(w)+2*np.sum(w*np.cos(j*k)))/-k**2-1)))
lP=1.616e-35; EP=1.221e19; hc=1.973e-16
E=1e4; print("Planck-length lattice, 10 TeV light: slowed by up to %.1e"%((E/EP)**2/8))
EQ=6.9e11; print("LHAASO quadratic limit E_QG2 > 6.9e11 GeV: 1-v at 10 TeV < %.1e, so spacing < %.1e m = %.1e Planck lengths"%(1.5*(E/EQ)**2,np.sqrt(12)/EQ*hc,np.sqrt(12)/EQ*hc/lP))
print("Collins et al. eq A.2 without the bracket's extra term, g^2/(6 pi^2): g=1 %.3f, g=0.3 %.4f"%(1/(6*np.pi**2),.09/(6*np.pi**2)))
V=lambda r: np.sinh(2*r)-2*r
for name,gam in (("1e20 eV proton",1e20/.938e9),("2 PeV electron",2e15/.511e6)):
    h=np.arccosh(gam); print("Claim C valence for %s, h=%.1f, d=1, c=1: %.1e"%(name,h,V(h)/V(1)))
