"""Alternative real Laplace-Gaussian audit of compact primitive-orbit seed."""
from fractions import Fraction as F
from math import pi, exp, sqrt, isqrt
from scipy.integrate import quad
import sympy as s
from functools import lru_cache

@lru_cache(None)
def R(q,k):
    return int(sum(d*s.mobius(q//d) for d in s.divisors(s.gcd(q,k))))
height={}
def l(z):
    if 0<=z<=F(1,4): return z*(1-16*z*z)**4
    n=(2*z.numerator+z.denominator)//(2*z.denominator)
    if n>=1 and abs(z-n)<=F(1,8):
        return height.get(n,F(0))*(1-64*(z-n)**2)**4
    return F(0)
for n in range(1,151):
    k=n+1
    height[n]=-sum((F(R(q,k),q*q)*l(F(k,q*q)-1) for q in range(2,isqrt(k-1)+1)),F(0))
    assert abs(height[n])<=F(203,1000)*(n+1)
    assert sum((F(R(q,k),q*q)*l(F(k,q*q)-1) for q in range(1,isqrt(k-1)+1)),F(0))==0
print("independent exact recursion and bump growth check: PASS")

# Numerically integrate the real Laplace formula over the compact supports.
# y≥64, truncate supports at n=k+8 and q≤floor√k+3; analytic bounds in note
# justify exact full limit, not a numerical truncation error certificate.
def scaled_I(y,k,q):
    saddle=k/(q*q)-1
    def f(z,val):
        a=pi*(1+z)
        # stable phi-2pi*k identity
        dif=(q*q*a-pi*k)**2/(q*q*a)
        return pi*sqrt(pi*y)/(q*sqrt(a))*val*exp(-y*dif)
    def integrate(lo,hi,fun):
        points=[p for p in [saddle,saddle+3/sqrt(y),saddle-3/sqrt(y)] if lo<p<hi]
        return quad(fun,lo,hi,points=points or None,epsabs=2e-12,epsrel=1e-9,limit=200)[0]
    val=integrate(0,0.25,lambda z:f(z,z*(1-16*z*z)**4))
    for n in range(1,k+9):
        if n in height and height[n]:
            h=float(height[n])
            val+=integrate(n-.125,n+.125,lambda z:f(z,h*(1-64*(z-n)**2)**4))
    return val
for y in (1024,4096,16384):
    c=sqrt(y)*sum(R(q,1)*scaled_I(y,1,q) for q in range(1,5))
    print("charge 1 scaled y",y,c)
assert abs(c-.5)<.01
for k in (10,18,26):
    for y in (256,1024,4096,16384,65536):
        terms=[R(q,k)*scaled_I(y,k,q) for q in range(1,isqrt(k)+4)]
        val=sum(terms)
        if y==65536:
            print("leading-envelope k",k,"y",y,"value",val,"largest sector",max(map(abs,terms)))
            assert abs(val)<0.001
print("independent real Gaussian-Laplace integral: PASS")
