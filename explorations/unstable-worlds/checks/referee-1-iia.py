"""Referee 1. IIA (1,1)-form sector on AdS4 x KE6: matrix as derived in referee-1.md, compared with B_iia.py's, and the unstable range of lambda. Seconds.
Units R_mn=g_mn, so lambda here is lambda/(2c^2) in the notation of 0810.2707. Bound: -9/4."""
import numpy as np
from scipy.optimize import brentq
def bgz(z):
    N=5+20*z+23*z*z; f=np.array([np.sqrt(1-9*z*z)*(1+2*z),z*np.sqrt(N),-z*np.sqrt(1-9*z*z),np.sqrt(N)]); return f*np.sqrt(6/(f[0]**2+3*f[1]**2+3*f[2]**2+f[3]**2))
def M(l,z):
    m,f2,f4,f6=bgz(z); s=np.sqrt(l); k=1
    A=np.array([[l+3*k+f2**2-f6**2,-2*f2*m-2*f4*f2,-2*f4*s],[-2*f2*m-2*f4*f2,l+m*m+f2*f2-f4*m-f6*f2,(f2-f6)*s],[-2*f4*s,(f2-f6)*s,l]])   # A11 as I derive it
    B=A.copy(); B[0,0]=l-2*k+2*f2**2+2*f4**2; assert abs(A-B).max()<1e-9      # B_iia.py's form of the first entry
    return 2*np.linalg.eigvalsh(A if l>0 else A[:2,:2])[0]
Z=np.linspace(-1/3,1/3,401); L=np.linspace(1e-6,8,1601)
T=np.array([[M(l,z)+2.25 for l in L] for z in Z]); bad=T<-1e-9
print('lambda (R_mn=g) unstable for some z with lambda>0: from',L[bad.any(0)].min() if bad.any() else None,'to',L[bad.any(0)].max() if bad.any() else None)
for z in (-1/3,-.32,-.3,-.268,-.2,-.1,0,.1,.2,.3,1/3):
    b=[l for l in L if M(l,z)<-2.25-1e-9]; print('z=%.3f'%z,'unstable lambda range',(round(min(b),3),round(max(b),3)) if b else None,'lam=0:',round(M(0,z),4),'flag 1.628:',round(M((9-33**.5)/2,z),4),'quadric 4/3:',round(M(4/3,z),4))
# threshold lam*: smallest lam such that every lam>=lam* is fine for all z
print('largest unstable lambda overall',L[bad.any(0)].max(), 'min over z,lam in [4/3,8]:',(T[:,L>=4/3].min()-2.25).round(4))
g=lambda z:M(0,z)+2.25
print('lam=0 crossings',brentq(g,-1/3+1e-9,-.2),brentq(g,.2,1/3-1e-9))
