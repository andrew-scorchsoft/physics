"""Exact Laguerre moving-continuum control and independent numerical integrals."""
import math
import sympy as sp
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_genlaguerre, gamma, roots_genlaguerre

u, q = sp.symbols('u q', nonnegative=True)
for N in range(1, 6):
    for M in range(1, 7):
        L = sp.assoc_laguerre(M, N, u)
        co = sp.Poly(L, u)
        # Independent factorial integration of the polynomial coefficients.
        integ = lambda k: sp.expand(sum(v * sp.factorial(N+k+j[0])/sp.factorial(N-1)
                                       for j,v in co.terms()))
        assert integ(-1) == 1
        assert all(integ(k) == 0 for k in range(M))
        # Rodrigues identity, independent symbolic differentiation.
        assert sp.expand(sp.exp(u)*sp.diff(u**(M+N)*sp.exp(-u),u,M)
                         /sp.factorial(M)-u**N*L)==0

N, M = 3, 4
def f(u):
    return u**N*np.exp(-u)*eval_genlaguerre(M,N,u)/gamma(N)
assert abs(quad(lambda u:f(u)/u,0,np.inf)[0]-1)<1e-10
assert abs(quad(f,0,np.inf)[0])<1e-9
nodes=[0., *roots_genlaguerre(M,N)[0], np.inf]
absolute_M=sum(quad(lambda u:u**M*abs(f(u)),lo,hi,epsabs=1e-7)[0]
               for lo,hi in zip(nodes[:-1],nodes[1:]))
# Evaluate the stable remainder rather than numerically cancel tiny transforms.
for y in (20, 40, 80):
    A=1/math.sqrt(y)
    s=y**-2
    for a in (.25, 1, 2):
        remainder = A*(-1)**M*(s/a)**(M+1)*quad(
            lambda u:u**M*f(u)/(1+s*u/a),0,np.inf,epsabs=1e-6)[0]
        assert abs(remainder)<=abs(A)*(s/a)**(M+1)*absolute_M*(1+1e-8)
        # independent transform, agreement limited by signed quadrature cancellation
        direct = A*s*quad(lambda u:f(u)/(a+s*u),0,np.inf,epsabs=1e-11)[0]
        assert abs(remainder-direct)<1e-10
    # Test exact analytic inverse-q contribution by independent numerical integral.
    assert abs(A*quad(lambda u:f(u)/u,0,np.inf)[0]-A)<1e-10
    uu=np.linspace(0,100,10001)
    # Two extremal axion phases suffice for positivity. Use a conservative
    # polynomial neutral reserve beta=1/y, broader than the profile.
    beta=1/y
    qq=s*uu
    wiggle=math.pi*math.exp(-2*math.pi*y)*abs(A)/y*abs(f(uu))
    assert np.all(beta*np.exp(-qq)>=wiggle)
# A fully analytic feedback density that modifies the q^1 threshold slope only
# at leading order and preserves BOTH normalising moments.
g=q*sp.exp(-q)*(1-2*q+q**2/2)
assert sp.integrate(g,(q,0,sp.oo))==0
assert sp.integrate(g/q,(q,0,sp.oo))==0
assert sp.limit(g/q,q,0,dir='+')==1
# Constructive comparison of exact local and moving kernels, N=1 and N>1.
for N in (1,2,5):
    for a in (1e-4,.01,.25):
        Q=1.3
        integral=quad(lambda q:a*q**(N-1)/(q+a),0,Q)[0]
        bound=a*math.log1p(Q/a) if N==1 else a*Q**(N-1)/(N-1)
        assert integral<=bound+1e-12
print("PASS: 30 exact moment families, independent Rodrigues, quadrature, positivity, feedback and endpoint checks")
