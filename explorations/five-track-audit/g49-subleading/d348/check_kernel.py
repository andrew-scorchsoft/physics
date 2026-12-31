#!/usr/bin/env python3
"""Exact source-jet curvature kernel and independent quadrature at n=0,1,2."""
import math
import sympy as s
import mpmath as mp
x=s.symbols('x', positive=True)

def weight(n,m,q):
    if 2*n < m+2*q:
        return 0
    return s.Rational(math.factorial(2*n+1),math.factorial(2*(n-q)-m)*(2*(n-q)+1))*x**(n-q)/math.factorial(n+1)

kernels={ (m,q):s.expand(weight(2,m,q)-2*weight(1,m,q)+weight(0,m,q)) for q in range(3) for m in range(5-2*q) }
for (m,q),K in kernels.items():
    print(m,q,K)
assert kernels[0,0]==s.assoc_laguerre(2,1,x)/3
assert s.integrate(x*s.exp(-x)*kernels[0,0]**2,(x,0,s.oo))==s.Rational(1,3)
for k in [0,1]:
    assert s.integrate(x**(1+k)*s.exp(-x)*kernels[0,0],(x,0,s.oo))==0
# Six-term D315 insertion: F_{mq} = half insertion divided by r.
for (m,q),F,expected in [( (0,0),1,0),((0,0),x,0),((1,0),1,0),((1,0),1/x,-s.Rational(2,3)),((0,1),1,s.Rational(2,3)),((0,0),1/x,s.Rational(1,3))]:
    assert s.integrate(x*s.exp(-x)*kernels[m,q]*F,(x,0,s.oo))==expected
# Independently integrate a smooth bounded nonpolynomial profile against angular moments,
# without using the factorial formula. Each source jet is tested separately.
mp.mp.dps=30
for m,q in kernels:
    def direct(n):
        if 2*n<m+2*q:return mp.mpf(0)
        ell=2*n-2*q-m
        ang=mp.quad(lambda u:u**(ell+m)/2,[-1,1]) /mp.factorial(ell)
        base=mp.quad(lambda u:u**(2*n)/2,[-1,1])/mp.factorial(2*n)
        integr=mp.quad(lambda r:2*r**(3+m+ell)*mp.exp(-r*r)/(1+r*r),[0,1,mp.inf])
        return ang/base*integr/mp.gamma(n+2)
    direct_curv=direct(2)-2*direct(1)+direct(0)
    K=s.lambdify(x,kernels[m,q],'mpmath')
    radial=mp.quad(lambda X:X*mp.exp(-X)*K(X)/(1+X),[0,1,mp.inf])
    assert abs(direct_curv-radial)<mp.mpf('1e-26'),(m,q,direct_curv,radial)
print('All nine jets, exact D315 curvature, Laguerre norm, and independent angular quadrature passed.')
