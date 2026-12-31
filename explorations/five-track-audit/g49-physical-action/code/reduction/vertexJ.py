"""SWY's printed 4-vertex integrand for ONE cyclic order (App. B): J=int_0^1 dx (1/x)(pi/2K)^2 (1-E/((1-x)K)).
Exact: dK/dx=(E-(1-x)K)/(2x(1-x)) => integrand=(pi^2/4) d(K^-2)/dx => J=(pi^2/4)(0-4/pi^2)=-1."""
import mpmath as mp
mp.mp.dps=30
f=lambda x:(1/x)*(mp.pi/2/mp.ellipk(x))**2*(1-mp.ellipe(x)/((1-x)*mp.ellipk(x)))
for e in (1e-6,1e-12,1e-20):
    X=1-mp.mpf(e); print(e,mp.quad(f,[mp.mpf('1e-12'),.5,.9,.999,.999999,1-mp.mpf(10)**-9,1-mp.mpf(10)**-12,1-mp.mpf(10)**-16,X] if e<1e-16 else [mp.mpf('1e-12'),.5,.9,.999,X]),'closed form',(mp.pi**2/4)/mp.ellipk(X)**2-1)
