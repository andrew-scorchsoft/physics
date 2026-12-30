"""Exploratory static relaxation of the already opened P65 sources.

A classical medium on an infinite cubic lattice with point cells.
No charge product is used to compute the connected energy.
"""
from math import pi
import numpy as np
from scipy.special import ive
from scipy.integrate import quad
from scipy.optimize import brentq
from flow import lattice


def scaled_bessel(n,x):
    # AMOS may return NaN at very large arguments. Here n<=128.
    if x < 1e8:
        return ive(n,x)
    v = 4*n*n
    return (1-(v-1)/(8*x)*(1-(v-9)/(16*x)*(1-(v-25)/(24*x))))/np.sqrt(2*pi*x)


def green(r):
    def integrand(x):
        t = (x/(1-x))**2
        return 2*x/(1-x)**3 * scaled_bessel(r, 2*t)*scaled_bessel(0, 2*t)**2
    return 4*pi*quad(integrand, 0., 1., epsabs=2e-14, epsrel=1e-10,
                     points=[.9, .99, .999])[0]


t = lattice(24, False)[0].ravel()
settings = [10., 15., (2.2,.15), (0.,-2.), (0.,.30), 7.]


def matter(i,x):
    """Return energy and downhill force at specified displacement."""
    f = 1-x
    item = settings[i]
    if isinstance(item,float):
        return f*item,item
    u,v = item
    U = u/f
    nu = (v-.30*x)/f
    def root(b):
        return (b+nu)/(1.96+U*(b+nu))-np.mean(1/(t+b))
    b = brentq(root,max(.01,-nu),4.,xtol=1e-15)
    a = 1/(t+b)
    d = 1-U*np.mean(a)
    z = 1/(1+1.96*np.mean(a*a)/d**2)
    p = z*((b+nu)/1.4)**2
    return f*(25-b),25-b+((.30-v)*z+u*p)/f


def equilibrate(indices, kernel):
    # Alternate the exact static Green solve and the level derivatives.
    x = np.zeros(len(indices))
    for _ in range(40):
        energies, forces = np.array([matter(i,y) for i,y in zip(indices,x)]).T
        new = kernel@forces
        if np.max(abs(new-x)) < 1e-15:
            return energies.sum()+.5*x@np.linalg.solve(kernel,x)
        x = new
    raise ArithmeticError('field did not settle')


def main():
    g0 = green(0)
    # Extrapolate towards zero mediator strength at fixed separation.
    e,q = np.array([matter(i,0) for i in range(6)]).T
    b = 25-e[2:5]
    d = q[2:5]-e[2:5]
    # r counts grid steps of length a_s, eps = G_*/a_s.
    for r in [8,32,128]:
        gr = green(r)
        print('r, r times axial Green function',r,r*gr)
        last = np.inf
        for eps in [1e-5,1e-6,1e-7]:
            single = np.array([equilibrate([i],np.array([[eps*g0]])) for i in range(6)])
            mat = np.empty((6,6))
            for i,j in np.ndindex(6,6):
                energy = equilibrate([i,j],eps*np.array([[g0,gr],[gr,g0]]))
                mat[i,j] = (single[i]+single[j]-energy)/(eps*gr)
            sv = np.linalg.svd(mat,compute_uv=False)
            row = mat[0]+mat[1]-mat[2:5]
            col = (mat[:,0,None]+mat[:,1,None]-mat[:,2:5]).T
            diff = np.outer(b-d,q)
            error = np.max(abs(mat-np.outer(q,q)))
            print('  G*/a_s, max entry error, s2/s1, row/column errors, reciprocity',
                  eps,error,sv[1]/sv[0],np.max(abs(row-diff)),
                  np.max(abs(col-diff)),np.max(abs(mat-mat.T)))
            assert np.all(mat>0) and error<last
            last = error
        assert last<.02 and sv[1]/sv[0]<1e-5
    assert abs(r*gr-1)<1e-4


if __name__=='__main__':
    main()
