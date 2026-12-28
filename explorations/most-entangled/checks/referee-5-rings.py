"""Theorem 3: is X really non-additive, and is it the linking that matters?
Works from K_ij itself: K_{r phi}(theta) on a sphere r=const inside I is tabulated, projected on the odd harmonics to get P_l,
and X's angular density sum_l (2 lam/mu) P_l P'_l is summed.  The radial factor int g2/r^2 dr is left out.  Expected: 8 pi for rings that link
(so X-cross = 8 pi/R int g2/r^2), 0 for coaxial rings that don't.  Seconds."""
import numpy as np
from numpy.polynomial import legendre as Lg
P=np.pi; x,w=Lg.leggauss(4000); th=np.arccos(x); sn=np.sin(th)
S=lambda u:(lambda a,b:a/(a+b))(np.exp(-1/np.clip(u,1e-9,1)),np.exp(-1/np.clip(1-u,1e-9,1)))
def d(f):   # spectral theta-derivatives through a dense Chebyshev fit
    t=lambda z:(z+1)*P/2; n=3000; c=np.cos(P*(np.arange(n)+.5)/n); import scipy.fft as F
    co=F.dct(f(t(c)),type=2)/n; co[0]/=2; T=np.polynomial.chebyshev; D1=T.chebder(co)*2/P; D2=T.chebder(D1)*2/P
    z=2*th/P-1; return T.chebval(z,co),T.chebval(z,D1),T.chebval(z,D2)
def Krphi(f):   # K_{r phi} r^2/sin = -d_theta F, F=(Lap+2)f ; return F and the trace-free Hessian of f (the K_{theta phi} part)
    f0,f1,f2=d(f); return f2+f1*x/sn+2*f0, f2-f1*x/sn
Q1=lambda t:.5*np.cos(t)*np.log((1+np.cos(t))/(1-np.cos(t)))-1
def frame(a): # Q_1 between a and pi-a, smooth at the poles
    def f(t):
        s=np.minimum(t,P-t); m=S((s-.4*a)/(.6*a)); tt=np.clip(t,.3*a,P-.3*a); return Q1(tt)*m
    return f
ring=lambda b1,b2:(lambda t:(1-S((t-b1)/(b2-b1)))*np.cos(t))
def pl(F,n): # P_l/r.. from K_{rA}=eps d_A F: P_l r = coefficient of F
    out=[];pm,p=np.ones_like(x),x.copy()
    for l in range(1,n):
        if l>1: pm,p=p,((2*l-1)*x*p-(l-1)*pm)/l
        out.append((w*F*p).sum()*np.sqrt(2*P*(2*l+1)/2))
    return np.array(out)
n=700; l=np.arange(1,n); lam=l*(l+1.); mu=np.where(l>1,lam-2,1)
def cross(f,g):
    F,H=Krphi(f); G,J=Krphi(g); a,b=pl(F,n),pl(G,n)
    act=lambda *q:np.max([abs(z) for z in q],0)>1e-6
    both=(act(F-0,)&act(G,J)).sum()      # inside I the K_{theta phi} part of K_1 is zero (g1'=0)
    return (2*lam/mu*a*b)[1:].sum(),both,abs(a[0]),abs(b[0])
print('linked   (expect 1, overlap 0): %.9f /8pi  overlap %d  l=1 parts %.1e %.1e'%((lambda z:(z[0]/(8*P),*z[1:]))(cross(frame(.6),ring(1.,1.8)))))
print('linked   (expect 1, overlap 0): %.9f /8pi  overlap %d  l=1 parts %.1e %.1e'%((lambda z:(z[0]/(8*P),*z[1:]))(cross(frame(.7),ring(.9,2.2)))))
print('unlinked (expect 0, overlap 0): %.9f /8pi  overlap %d  l=1 parts %.1e %.1e'%((lambda z:(z[0]/(8*P),*z[1:]))(cross(ring(.4,1.1),ring(1.6,2.5)))))
