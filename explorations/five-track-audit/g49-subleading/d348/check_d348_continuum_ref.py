"""Independent continuum-control arithmetic and operator-bound checks."""
import sympy as s
import mpmath as mp
v=s.symbols("v",positive=True)
P=v**2-s.Rational(22,19)*v+s.Rational(39,133)
vals=[]
for n in range(3):
    q=v-s.Rational(2*n,n+4)+s.Rational(n*(2*n+1),2*(n+4)*(n+3))/v
    w=v**(n+1)*(1-v)**2
    vals.append(s.integrate(s.expand(w*P*q),(v,0,1))/s.integrate(w,(v,0,1)))
assert vals==[0,0,-s.Rational(1,2793)]
print("continuum-control moments",vals)
mp.mp.dps=35
for A in [mp.mpf("0.003"),mp.mpf("2.7")]:
    for m in range(3):
        # S3 area / (2π)^4 = 1/(8π²)
        actual=mp.quad(lambda k:k**3/(k*k+A)**(m+3),[0,mp.sqrt(A),1,mp.inf])/(8*mp.pi**2)
        exact=1/(16*mp.pi**2*(m+1)*(m+2)*A**(m+1))
        assert abs(actual/exact-1)<mp.mpf("1e-28")
for d in (4,6):
    for L in (mp.mpf(".2"),mp.mpf("3.1")):
        area=2*mp.pi**(mp.mpf(d)/2)/mp.gamma(mp.mpf(d)/2)
        direct=area/(2*mp.pi)**d*mp.quad(lambda k:k**(d-3)*mp.exp(-L*k*k),[0,1,mp.inf])
        exact=(4*mp.pi)**(-mp.mpf(d)/2)*L**(1-mp.mpf(d)/2)/(mp.mpf(d)/2-1)
        assert abs(direct/exact-1)<mp.mpf("1e-28")
        assert exact== (1/(16*mp.pi**2*L) if d==4 else 1/(128*mp.pi**3*L**2)) or abs(exact/(1/(16*mp.pi**2*L) if d==4 else 1/(128*mp.pi**3*L**2))-1)<mp.mpf("1e-30")
# Finite-dimensional separable model checks composition at fixed x0
# and verifies the HS bound and the trace-power estimate algebraically.
import numpy as np
rng=np.random.default_rng(8)
k=np.linspace(-2,2,29)+.013
f=np.exp(-k*k/2); u=f*np.exp(1j*k*.7); c=1/(k*k)
rho=.01
V=rho*np.outer(u,u.conj())
C=np.diag(c)
cl=np.vdot(u,c*u).real
assert np.allclose(V@C@V,rho*cl*V)
B=np.sqrt(c)[:,None]*V*np.sqrt(c)[None,:]
assert np.isclose(np.linalg.norm(B,"fro"),rho*np.sum(f*f*c))
for m in (2,3,4):
    assert abs(np.trace(np.linalg.matrix_power(B,m)))<=np.linalg.norm(B,"fro")**2*np.linalg.norm(B,2)**(m-2)*(1+1e-10)
print("continuum gamma, heat, rank-one and HS assertions passed")
