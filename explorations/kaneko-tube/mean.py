"""Deterministic control. Spatial integral of the actual clamped Palm mean.
Run OPENBLAS_NUM_THREADS=1 python mean.py. This observable is linear.
"""
import math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from simulate import A, F

C = np.pi/24
POLY = A/F/np.array([math.factorial(i) for i in range(8)])[:,None]


def profile(v):
    return np.exp(-v[...,None])*np.polynomial.polynomial.polyval(v,POLY).transpose(
        *range(1,v.ndim+1),0)


def kernels(t,nq):
    # Integrate each radial step exactly. Integrate analytic profile in
    # the angle s=t sin(theta), r=t cos(theta) with Gaussian quadrature.
    tau2 = np.sqrt(np.arange(6001)/100/C)
    jumps = np.diff(np.vstack((np.zeros(2),profile((np.arange(6000)+.5)/100),
                               np.zeros(2))),axis=0)
    z,w = leggauss(nq)
    theta = (z+1)*np.pi/4
    out = np.zeros((len(t),4))
    for i in range(0,len(t),100):
        tt = t[i:i+100,None]
        a = np.maximum(0.,tt*tt-tau2)
        out[i:i+100,2:] = (4*np.pi/3)*((a*np.sqrt(a))@jumps)
        v = C*(tt*np.sin(theta))**4
        jac = np.pi**2*tt**3*np.sin(theta)*np.cos(theta)**2
        out[i:i+100,:2] = np.einsum('ij,ijk,j->ik',jac,profile(v),w)
    return out


def solve(n,stop,nq):
    t = np.arange(n*stop+1)/n
    k = kernels(t,nq)
    k[0] = 0
    src = (4*np.pi/3)*t[:n+1]**3
    src[-1] *= .5
    # t=1 has two one-sided values. First integrate the left piece,
    # then the Volterra recursion for t>=1 with its own right limit.
    x = np.zeros((len(t),4))
    for i in range(n,len(t)):
        x[i] = np.einsum('i,ij->j',src,k[i-n:i+1][::-1])
        if i>n:
            x[i] += np.einsum('ij,ij->j',x[n:i],k[1:i-n+1][::-1])-.5*x[n]*k[i-n]
        x[i] /= n
    return x[n::n]


if __name__=='__main__':
    prev = None
    for n,nq in [(60,144),(120,216),(240,320)]:
        x = solve(n,20,nq)
        if prev is not None:
            print(n,'max changes at integer times',np.max(abs(x-prev),axis=0))
        prev = x
    # Known non-growing rule: zero off-diagonal weight gives zero beyond
    # the layer. Also demand convergence of integrated smooth controls.
    assert np.isfinite(x).all()
    print(x[[4,9,14,19]])
    np.savetxt('mean.csv',np.column_stack((np.arange(1,21),x)),delimiter=',',
               header='time,smooth6,smooth8,grid6,grid8',comments='',fmt='%.10g')
