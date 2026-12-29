"""Independent delay-space quadrature for the two cited roots (NumPy + SciPy).
Run with OPENBLAS_NUM_THREADS=1. Diagnostic only, no interval claims.
"""
from math import pi
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import gamma, digamma, factorial

v = pi/24
tau = (np.arange(6001)/100/v)**.25
mid = (np.arange(6000)+.5)/100
weights, continuous, local = [], [], []
for free in [(47.01, -16.704), (13.553, -7.028, 15.844, -10.331)]:
    a = np.array([1., 0., 0., 0., *free])
    k = np.arange(a.size)
    def moment(p):
        h = (p+1)/4
        return gamma(k+h)/factorial(k)/(4*v**h)
    A = np.stack([moment(p) for p in [1,3,5]])
    a[1:4] = np.linalg.solve(A[:,1:4], -A@a)
    f0 = pi/2 * (moment(3)*(digamma(k+1)-np.log(v))) @ a
    f = np.exp(-mid)*np.polynomial.polynomial.polyval(mid,a/factorial(k))
    print('moments', [f @ np.diff(tau**p)/p for p in [2,4,6]], 'F0',f0)
    weights.append(np.diff(np.r_[0., f, 0.]))
    continuous.append(a/factorial(k))
    local.append(f0)
steps = np.array(weights).T
s = np.array([.342854607053+.387406260006j, .307839091110+.344833450161j])

# Integrate the signed delay profile itself, no K2 primitive.
for n in [6,10,16]:
    edges = np.r_[tau, np.arange(5,141)]
    nodes, wt = leggauss(n)
    half = np.diff(edges)/2
    t = (edges[:-1,None]+half[:,None]*(1+nodes)).ravel()
    dt = (half[:,None]*wt).ravel()
    P = np.empty((t.size,2))
    for i in range(0,len(t),128):
        d = np.maximum(t[i:i+128,None]**2-tau**2, 0.)
        P[i:i+128] = (d*np.sqrt(d)) @ steps * (4*pi/3)
    integrands = np.exp(-s*t[:,None])*dt[:,None]*P
    residual = abs(integrands.sum(axis=0)-local)
    if n == 16 and (np.max(residual)>1e-8 or np.min(abs(t @ integrands))<1):
        raise ArithmeticError("Table transform replay differs from root certificate")
    print(n, 'residual', residual,
          'abs derivative', abs(t @ integrands))
# Smooth controls by independent nested integration of the rapidity form.
for n in [100,200,400]:
    nodes, wt = leggauss(n)
    t = 3*(1+nodes)
    eta = 10*(1+nodes)
    for q,a,F in zip(s,continuous,local):
        f = np.exp(-v*t**4)*np.polynomial.polynomial.polyval(v*t**4,a)
        H = np.exp(-q*np.outer(t,np.cosh(eta))) @ (10*wt*np.sinh(eta)**2)
        print(n, 'smooth |F(q)-F0|', abs(4*pi*H@(3*wt*t**3*f)-F))
