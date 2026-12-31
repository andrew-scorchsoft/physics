"""Exact D4F4 cut/partial-wave normalization and conditional moment checks."""
import sympy as q
import numpy as np
x,s,M,r,R,C,g,xi,L,h=q.symbols('x s M r R C g xi L h', positive=True)
pi=q.pi
P2=q.legendre(2,x)
V=s**2*(3+x*x)/2
lam=4*pi**3/M**4
beta1=pi*r*R/(4*M**4)
assert q.expand(V-s**2*(q.Rational(5,3)+P2/3))==0
assert q.integrate(V,(x,-1,1))/2==5*s**2/3
# 1/2! x dPhi2 gives 1/(16pi), linear interference factor 2
cut=q.simplify(lam**2*s**4/(16*pi)*2*beta1*q.integrate(V,(x,-1,1))/2)
assert cut==5*pi**6*r*R*s**6/(6*M**12)
# A=4K times reduced amplitude; Im(-log(-s-i0))=pi
K=s**2/4
logcoeff=q.simplify(cut/(2*pi*K*s**4))
assert logcoeff==5*pi**5*r*R/(3*M**12)
a4=2*pi**4*r*R/M**8
da4=q.integrate(cut/s**5/pi,(s,0,L))
assert da4==5*pi**5*r*R*L**2/(12*M**12)
assert q.simplify(da4/a4)==5*pi*L**2/(24*M**4)
assert q.simplify((da4/a4).subs(L,xi**2*M**2*q.sqrt(g)))==5*pi*g*xi**4/24
# A=32 pi sum_J (2J+1) f_J P_J
f2=q.simplify(q.integrate(lam*s**2*beta1*V*P2,(x,-1,1))/(64*pi))
assert f2==pi**3*r*R*s**4/(480*M**8)
assert q.integrate(P2,(x,-1,1))==0
assert q.integrate(P2**2,(x,-1,1))==q.Rational(2,5)
# exact leading pure-open optical theorem, f0=lam*s²/(32pi)
f0=lam*s**2/(32*pi)
assert q.simplify(64*pi*f0**2-lam**2*s**4/(16*pi))==0
# Interference reproduces the forward full angular cut
f01=q.integrate(lam*s**2*beta1*V,(x,-1,1))/(64*pi)
assert q.simplify(64*pi*2*f0*f01-cut)==0
# Neutral Fourier residual subtracts exact complex f2,0, including neutral
# action-2 term; positive/negative first charges equal at local CP-even order.
normal=q.simplify(2*f2**2)
assert normal==pi**6*r**2*R**2*s**8/(115200*M**16)
assert q.expand((1+C*h)**2).coeff(h)==2*C
# Exact Parseval discrete trigonometric polynomial with arbitrary complex
# ordinary + neutral amplitude (neither assumed small), signed first harmonics.
rng=np.random.default_rng(382)
theta=2*np.pi*np.arange(64)/64
for n in range(100):
    coef=rng.normal(size=7)+1j*rng.normal(size=7)
    coef[2]=coef[4] # CP-even first harmonic; other harmonics arbitrary
    amp=np.exp(1j*theta[:,None]*np.arange(-3,4))@coef
    variance=np.mean(abs(amp)**2)-abs(np.mean(amp))**2
    assert abs(variance-np.sum(np.abs(np.delete(coef,3))**2))<1e-11
    assert variance+1e-11 >=2*abs(coef[4])**2
    # Equivalent pairwise difference observable; no assumption coefficient 0 real
    assert abs(variance-.5*np.mean(abs(amp[:,None]-amp[None,:])**2))<1e-11
print('exact p12 cut, crossing log, low-energy self-feedback ratio, J2 amplitude and neutral variance passed')
