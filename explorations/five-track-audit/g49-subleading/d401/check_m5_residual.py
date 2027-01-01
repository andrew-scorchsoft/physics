#!/usr/bin/env python3
"""D401: physical HK pole and matching checks, not an instanton calculation."""
import math
import mpmath as mp
import sympy as sp
mp.mp.dps = 60

# HK (27), real COM channel. Their alpha'=2 convention, t=-2 p1.p2.
E = sp.symbols('E', positive=True)
eta = sp.diag(-1, *([1]*9))
D = sp.diag(*([1]*4), *([-1]*6))
vec = lambda *args: sp.Matrix(list(args)+[0]*(10-len(args)))
p, r, q = vec(E,E), vec(E,-E), -vec(2*E,0,0,0,2*E)
y, z = vec(0,0,1), vec(0,0,0,1)
eps = y*y.T-z*z.T
P = eps*D
assert all((v.T*eta*v)[0] == 0 for v in (p,r,q))
assert P*q == sp.zeros(10,1)
assert sp.trace(eta*P) == 0
dot = lambda a,b: (a.T*eta*b)[0]
t = -2*dot(p,r)
assert t == 4*E**2
# All q/xi and cross p/xi terms vanish for this channel.
assert all(dot(a,y)==0 for a in (q,D*q,p,r))
K_linear = -4*dot(y,y)*(p*r.T+r*p.T)
K_quad = -4*dot(y,y)*eta+16*y*y.T
K = sp.trace((t*K_linear+t**2*K_quad).T*P)
assert sp.simplify(K-16*t*t)==0

H = lambda a: mp.gamma(1-a)/mp.gamma(1-a/2)**2
f = lambda a: mp.tan(mp.pi*a/2)/(mp.pi*a/2)
for m in range(8):
    n=2*m+1
    R=mp.factorial(2*m)/(mp.mpf(16)**m*mp.factorial(m)**2*mp.pi)
    d=mp.mpf('1e-25')
    got=d*H(n-d)
    assert abs(got/R-1)<mp.mpf('1e-21'), (n,got,R)
    assert abs(d*f(n-d)/(4/(mp.pi**2*n))-1)<mp.mpf('1e-21')
    even=n+1
    assert abs(H(even-d))<mp.mpf('1e-23')
# Exact leading near-pole moment coefficient without replacing H by residue.
for eps in (mp.mpf('1e-4'),mp.mpf('1e-6')):
    J = mp.quad(lambda a:H(a)**2/a,[mp.mpf('.8'),1-eps])+mp.quad(lambda a:H(a)**2/a,[1+eps,mp.mpf('1.2')])
    assert abs(eps*J-2/mp.pi**2)<10*eps
# Matched inclusive area and branching. Use variable v, physical eta>0.
R=mp.mpf('0.17'); v0=mp.mpf('2.3'); delta=mp.mpf('.3')
for eta0 in (mp.mpf('1e-3'),mp.mpf('1e-5')):
    rho=lambda v:R*eta0/((v-v0)**2+eta0**2)
    # exact integrated central area, approaches pi R; branching sum = 1.
    area=2*R*mp.atan(delta/eta0)
    assert abs(area/(mp.pi*R)-1)<3*eta0
    bs=(mp.mpf('.21'),mp.mpf('.39'),mp.mpf('.4'))
    assert abs(sum(b*area for b in bs)-area)<mp.mpf('1e-55')
    for j in (2,4):
        moment=2/mp.pi*mp.quad(lambda u:R/(1+u*u)/(v0+eta0*u)**(j+1),[-delta/eta0,0,delta/eta0])
        assert abs(moment/(2*R/v0**(j+1))-1)<3*eta0
# Leading variation of pole moments: differentiate exact narrow-delta moments.
r, v, dr, dv=sp.symbols('r v dr dv',positive=True)
M2,M4=2*r/v**3,2*r/v**5
Dvar=lambda func: sp.diff(func,r)*dr+sp.diff(func,v)*dv
assert sp.simplify(Dvar(M4)-Dvar(M2)/v**2+4*r*dv/v**6)==0
print('D401 physical HK polarization, odd residues, even zeros, excluded moment and inclusive pole matching passed')
