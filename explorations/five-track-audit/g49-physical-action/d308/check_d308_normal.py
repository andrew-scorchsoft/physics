#!/usr/bin/env python3
"""Exact limits, independent quadrature and dyadic threshold for finite-level D308 countermodels.

This is a model test, NOT the OSFT integral. The finite dyadic cases check
margins of the stated sufficient criterion, not the underlying B1 proof.
"""
import math
from scipy.integrate import quad


def shell_inner(a2, bp, p, heavy=0):
    """Integral over positive t of exp(-a2*t**2-bp*t**p)."""
    return quad(lambda t: math.exp(-a2*t*t-bp*t**p)/math.sqrt(1+heavy*t*t), 0, 12, epsabs=1e-11, epsrel=1e-10)[0]


def base(g, m=4, heavy=False):
    # Light scaling X=g^.25*x, Y=g^.25*y; positive quadrants times four.
    b = g**(m/2-1)
    def outer(y):
        a = max(y, b**(1/(2*m)))
        return 4*y*y*math.exp(-y**4)*shell_inner((y/a)**2, b/a**(2*m), 2*m, math.sqrt(g)/a**2 if heavy else 0)/a
    return quad(outer, 0, 5, points=[b**(1/(2*m))*q for q in (1, 2, 5, 10)], epsabs=1e-11, epsrel=1e-10, limit=200)[0]


def escaped(g, m=4, r=2, heavy=False):
    # Independent anisotropic scaling X=g^(1/(2m))*u, Y=g^(1/2-1/(2m))*v.
    b = g**(1-2/m)
    def outer(u):
        a = max(u, b**.25)
        return 4*u**(2*r)*math.exp(-u**(2*m))*shell_inner((u/a)**2, b/a**4, 4)/a/math.sqrt(1+g**(1/m)*u*u if heavy else 1)
    return quad(outer, 0, 4, points=[v for q in (1, 2, 5, 10) if (v:=b**.25*q)<4], epsabs=1e-11, epsrel=1e-10, limit=200)[0]


expected_base = math.pi/2
expected_escaped = math.pi/4
print("Analytic baseline %.12f, escape %.12f, total %.12f" % (expected_base, expected_escaped, expected_base + expected_escaped))
for g in (1e-4, 1e-8, 1e-16, 1e-28):
    a, b = base(g), escaped(g)
    print(f"g={g:.0e}: baseline {a:.10f}, escaped {b:.10f}, total {a+b:.10f}")
for g in (1e-4,1e-8,1e-16,1e-28):
    a,b=base(g,heavy=True),escaped(g,heavy=True)
    print(f"coupled heavy g={g:.0e}: baseline {a:.10f}, escaped {b:.10f}, total {a+b:.10f}")
assert abs(base(1e-28,heavy=True)-expected_base)<1e-6
assert abs(escaped(1e-28,heavy=True)-expected_escaped)<1e-6
assert abs(base(1e-28)-expected_base)<1e-6
assert abs(escaped(1e-28)-expected_escaped)<1e-6
# independent normalized heavy determinant accumulation: at each fixed L factor -> 1
# but L~g^-1/2 -> exp(-x^2/2). Compare whole one-dimensional integral.
real_limit = math.gamma(.25)/2
joint_limit = 2*quad(lambda x: math.exp(-x**4-x*x/2), 0, 6)[0]
for g in (1e-2, 1e-4, 1e-8):
    fixedL = 2*quad(lambda x: math.exp(-x**4-.5*30*math.log1p(math.sqrt(g)*x*x)),0,6)[0]
    changingL = 2*quad(lambda x: math.exp(-x**4-.5*int(g**-.5)*math.log1p(math.sqrt(g)*x*x)),0,6)[0]
    print(f"g={g:.0e}: heavy factor fixed-L {fixedL:.10f}, joint-L {changingL:.10f}")
assert abs(changingL-joint_limit)<1e-4
assert abs(joint_limit-real_limit)>.1
print(f"Heavy determinant limits fixed {real_limit:.10f}, joint {joint_limit:.10f}")
# Check D307 mass perturbation condition using general exponent alpha and deletion budget.
# Each node absorbs g^beta with beta=d/2 and h=g, Gaussian cutoff lambda=1/2.
for p in range(21):
    for q in range(21):
        if p+q < 1 or (p,q)==(1,0): continue
        m=p+q-1
        alpha=8*m+6*q
        for d in range(1, 8*m+8*q+1):
            beta=d/2
            nu=1.5*d-alpha
            assert beta-.5*max(nu,0)>0
for q in range(2,21):
    alpha=14*(q-1)
    for d in range(1,16*(q-1)+1):
        assert d/2-.5*max(1.5*d-alpha,0)>0
print('D307 finite mass-perturbation margin checks passed.')

import sympy as sp
X,Y=sp.symbols('X Y')
M=sp.Matrix([[0,Y,X**2,0],[-Y,0,0,-X**2],[-X**2,0,0,Y],[0,X**2,-Y,0]])
pf=M[0,1]*M[2,3]-M[0,2]*M[1,3]+M[0,3]*M[1,2]
assert sp.expand(pf-Y**2-X**4)==0
assert sp.factor(M.det()-pf**2)==0
for h in (1e-2,1e-6,1e-14):
    def outer(u):
        a=max(u,h**.5)
        return 4*u*u*math.exp(-u*u)*shell_inner((u*u+h*h)/a**2,h*h/a**4,4)/a
    val=quad(outer,0,10,points=[h**.5*q for q in (1,2,5,10)],epsabs=1e-11,epsrel=1e-10,limit=200)[0]
    print(f"unbounded h insertion h={h:.0e}: {val:.10f}, analytic limit {math.sqrt(math.pi):.10f}")
assert abs(val-math.sqrt(math.pi))<1e-6
print('Pfaffian determinant identity and unbounded regulator fixture passed.')
