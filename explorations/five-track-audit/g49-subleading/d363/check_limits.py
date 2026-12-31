"""Finite checks for AUDIT-LIMIT, in fixed units."""
import numpy as np
from scipy.special import eval_legendre, expit
from scipy.integrate import quad
import sympy as s

v,a,b = s.symbols("v a b", positive=True)
x,y,z,w = s.symbols("x y z w")
def dd(nodes,values):
    return sum(f/s.prod(q-p for p in nodes if p!=q) for q,f in zip(nodes,values))
vals = []
for sign,other in [(1,z),(-1,w)]:
    nodes = [s.I*a,-s.I*a,sign*s.I*b]
    vals.append(dd(nodes,[x,y,other]))
    kernel = sum(1/s.prod(v+side*q for q in nodes) for side in (-1,1))
    assert s.simplify(kernel-2*v/((v*v+a*a)*(v*v+b*b)))==0
assert s.simplify(sum(vals)/2-(z+w-x-y)/(2*(a*a-b*b)))==0
for om in (0.1,1.,2.5,6.):
    actual = quad(lambda u: np.cos(om*u)/np.cosh(u)**2,0,35,epsabs=1e-13,
                  epsrel=1e-13,limit=300)[0]
    arg = np.pi*om/2
    assert abs(actual-arg/np.sinh(arg))<1e-12
for t in [10.,20.,30.]:
    n = np.arange(1,70)
    pairs = np.sum(expit(2*(t-n))-expit(2*(t-n-2.**(-n))))
    assert 0<pairs<2.**(1-t)
for j in range(2,130,2):
    Y = j*(j+1)
    Z = np.geomspace(.001,Y,3000)
    P = eval_legendre(j,1-2*Z/Y)
    Q = P-1+Z
    assert np.all(Q>=5/36*np.minimum(Z**2,1))
    assert np.all((1-P)**2<=144/5*Q)
print("PASS even divided difference, Fourier multiplier, close pairs, spin deficit")
