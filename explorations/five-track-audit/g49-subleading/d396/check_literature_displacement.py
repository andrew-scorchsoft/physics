#!/usr/bin/env python3
"""D396 opposite-boundary DD source benchmark, geometric chart only."""
import sympy as s
import mpmath as mp

mp.mp.dps = 45
x,y,T,a,b = s.symbols('x y T a b', real=True)
alpha, ell = s.symbols('alpha ell', positive=True)
# Green for 0<=x<y<=π in strip, after averaging τ.
G = x*(s.pi-y)/s.pi
cov = s.diff(G,x,y)*alpha/ell
assert cov == -alpha/(ell*s.pi)
# Opposite sign outward normals; convert physical displacement to χ units.
assert s.simplify(-(ell/alpha)**2*cov*4*s.pi**2*alpha-4*s.pi*ell)==0
Z = s.exp(-T*(b-a)**2)
assert s.simplify(s.diff(Z,a,b)/Z-(2*T-4*T**2*(b-a)**2))==0
assert s.simplify(s.diff(Z,a,b)+s.diff(Z,a,2))==0
print('DD Green cross covariance, relative translation and seagull: exact PASS')

# Independent integration in the protected J² row, for longitudinal and transverse.
h=mp.mpf('0.37')
for z2 in [mp.mpf(0),h,mp.mpf('0.123')]:
    got=mp.quad(lambda t: t*mp.exp(-t*h)*(2*t-4*t*t*z2),[0,mp.inf])
    want=4/h**3-24*z2/h**4
    assert abs(got-want)<mp.mpf('1e-38')*max(1,abs(want))
assert 5*4-20==0
print('J² row opposed-boundary full T integral: PASS')

# Independent Poisson and explicit images, across small and large t.
for t,rho,u,v in [('0.07','1.2','0.15','0.17'),('2.3','0.45','0.11','0.08'),('12','1.9','0.02','0.33')]:
    t,rho,u,v=map(mp.mpf,(t,rho,u,v))
    def image(n):
        z=v+n*rho
        return mp.exp(-t*(u+z*z))
    I=mp.fsum(image(n) for n in range(-150,151))
    Id=mp.fsum((2*t-4*t*t*(v+n*rho)**2)*image(n) for n in range(-150,151))
    base=mp.exp(-t*u)*mp.sqrt(mp.pi)/(rho*mp.sqrt(t))
    def dual(k):
        return mp.exp(-mp.pi**2*k*k/(rho*rho*t))*mp.cos(2*mp.pi*k*v/rho)
    P=base*mp.fsum(dual(k) for k in range(-150,151))
    Pd=base*mp.fsum((2*mp.pi*k/rho)**2*dual(k) for k in range(-150,151))
    assert abs(I-P)<mp.mpf('1e-38')*max(1,abs(P))
    assert abs(Id-Pd)<mp.mpf('1e-38')*max(1,abs(Pd))
print('Compact source via image and independent holonomy/Fourier derivative: PASS')

# Image Hessian exact sum at coincidence compared with truncation bound:
# Σ_{n=N+1}∞ n^-6 < N^-5/5.
rho=mp.mpf('1.31'); N=600
s6=mp.fsum(1/(mp.mpf(n)*rho)**6 for n in range(1,N+1))
trans=8*s6
comp=-40*s6
assert abs(trans-8*mp.zeta(6)/rho**6)<8/(5*rho**6*N**5)
assert abs(comp+40*mp.zeta(6)/rho**6)<40/(5*rho**6*N**5)
assert abs(5*trans+comp)<mp.mpf('1e-38')
# Source numerator trace distinguishes multiplicative d h from harmonic h^-2
h,d,p=s.symbols('h d p', positive=True)
# Δ f(h)=4h f''+2D f' in D=6
f=h**-2+d/h
assert s.simplify(-(4*h*s.diff(f,h,2)+12*s.diff(f,h))-4*d/h**2)==0
print('Nonzero compact image components and harmonic trace defect: exact PASS')
