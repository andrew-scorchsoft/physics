"""Checks Theorem A by histogram, without using its proof. Radial measures in H^3 and on the light sphere.
For a spread that is even in angle with radial law p(r), the distance under a boost is computed from densities."""
import numpy as np
from numpy.polynomial.legendre import leggauss
c,wc=leggauss(4000)
def tv(f, h, R):
    # f(r): density against hyperbolic volume (unnormalised), support r<R
    r=np.linspace(1e-6,R+h,6001); dr=r[1]-r[0]
    F=np.where(r<R,f(r),0.0); vol=np.sinh(r)**2
    Z=2*np.sum(F*vol)*dr
    tot=0
    for ri,Fi,Vi in zip(r[::6],F[::6],vol[::6]):
        ch=np.cosh(ri)*np.cosh(h)-np.sinh(ri)*np.sinh(h)*c
        rp=np.arccosh(np.maximum(ch,1)); G=np.where(rp<R,f(rp),0.0)
        tot+=Vi*np.sum(wc*np.abs(Fi-G))
    return .5*tot*dr*6/Z
for h in (0.2,0.693147,2.0):
    print("h=%.3f bound tanh(h/2)=%.4f"%(h,np.tanh(h/2)))
    null=.5*np.sum(wc*np.abs(1-(np.cosh(h)-np.sinh(h)*c)**-2))/2
    print("   even light rays      %.4f"%null)
    for R in (1,3,8,20,60):
        print("   R=%2d  uniform %.4f   exp(-2r) %.4f   (r/sinh r)^2 %.4f"%(R,tv(lambda r:np.ones_like(r),h,R),tv(lambda r:np.exp(-2*r),h,R),tv(lambda r:(r/np.sinh(r))**2,h,R)))
# random lumpy measures: exact lower-bound statistic (window mass) averaged over boosts
rng=np.random.default_rng(1); worst=9
for _ in range(2000):
    m=rng.integers(1,30); v=np.tanh(rng.exponential(rng.uniform(.1,20),m)); w=rng.dirichlet(np.ones(m)); h=rng.uniform(.05,4)
    worst=min(worst,np.sum(w*np.minimum(1,np.tanh(h/2)/v))/np.tanh(h/2))
print("random spreads: smallest window mass / bound = %.6f"%worst)
# 1+1: uniform in rapidity on [-R,R] -> h/(2R)
print("1+1, R=50, h=1:",1/(2*50))
