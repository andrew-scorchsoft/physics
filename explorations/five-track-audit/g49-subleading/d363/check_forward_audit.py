"""Independent checks for AUDIT-FORWARD.md. No string probabilities inferred."""
import math
from fractions import Fraction as F
import numpy as np
import sympy as s
from scipy.integrate import quad
from scipy.special import eval_legendre, spherical_jn

a = math.exp(-1)
def density(u):
    return (math.exp(-abs(u))-a*a*math.exp(abs(u)))/(2*(1-a)**2)

def q(t):
    return (1+a*a-2*a*math.cos(t))/(1-a)**2/(1+t*t)

def integrate(f):
    return quad(f, -1, 1, points=[0], epsabs=1e-13)[0]

L = 32
# g'' = g on each open interval, with jumps of g' at -1,0,1.
tv2 = 1 + (1+a*a+2*a)/(1-a)**2
tv1 = 2*density(0)
assert abs(integrate(density)-1) < 1e-13
u = s.symbols("u", real=True)
expr = (1+s.exp(-2)-2*s.exp(-1)*s.cos(u))/(1-s.exp(-1))**2/(1+u*u)
for m in range(1,9):
    expr = s.diff(expr,u)
    fun = s.lambdify(u,expr,"numpy")
    assert 1+tv2+2*m*tv1+m*(m-1) < L**m
    for t in [0, .4, 3, 2*math.pi, 13]:
        expected = integrate(lambda x: ((1j*x)**m*np.exp(1j*t*x)).real*density(x))
        assert abs(fun(t)-expected) < 3e-9
        assert abs(expected) < L**m*q(t)
        assert q(t) >= 1/(1+t*t)-1e-14

D = 9*L**2
C = 100*D
delta = F(1,C)
for n in [3,5]:
    err = n*(n+1)*delta + (1-D*delta)**(-n) - 1
    assert 0 < err < 1
    # Coefficients from direct convolution, including the left-cut shift.
    terms = np.zeros(15,complex)
    terms[0] = 1
    for j in range(1,n+1):
        geom = [1/(1+1j*j/C)**(l+1) for l in range(15)]
        terms = np.convolve(terms,geom)[:15]
    assert abs(2*terms[0].real-2) < n*(n+1)/C
    for l in range(1,15):
        assert abs(terms[l]) <= math.comb(n+l-1,l)+1e-12
    for r in [.005,1,2.99]:
        crossed = np.prod([1/(1-r/C+1j*j/C) for j in range(1,n+1)])
        assert abs(crossed-np.polynomial.polynomial.polyval(r/C,terms)) < 2e-15

# Plane-wave angular integral for a radial shell in Fourier space.
for j in [0,1,2,5,16,40]:
    for z in [.25,3,12,53]:
        projected = quad(lambda x: eval_legendre(j,x)*spherical_jn(0,z*math.sqrt(2-2*x)),
                         -1,1,epsabs=2e-13,limit=200)[0]
        assert abs(projected-2*spherical_jn(j,z)**2) < 2e-12

# Saturated bound for a neutral line, arbitrary signed/charged subweights below it.
v, M, y = s.symbols("v M y", positive=True)
A2 = 4*s.pi**3/M**4
line = A2*s.pi*v**3/2
assert s.simplify(2*line/(s.pi*v**5)-A2/v**2)==0
budget = A2/v**2 * M**8*s.exp(2*s.pi*y)/(2*s.pi**4)
assert s.simplify(budget.subs(v,M**2*s.exp(s.pi*y)*s.sqrt(y))-2/(s.pi*y))==0
print("PASS probability, Fourier derivative bounds, crossed series, spherical projection, tail")
