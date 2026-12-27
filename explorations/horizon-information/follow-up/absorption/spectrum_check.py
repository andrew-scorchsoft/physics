"""D81 scalar shooting against piecewise linear Ritz, not a PDE solve."""
import numpy as np
from scipy.linalg import eigh, null_space
from scipy.optimize import brentq


def shooting(gamma, returning):
    if np.isinf(gamma):
        return (4 if returning else 2)**2 * np.pi**2
    b = gamma/4
    if not returning:
        fn = lambda k: k*np.cos(k)+b*np.sin(k)
        k = brentq(fn, 1., np.pi)
    else:
        fn = lambda k: k*k*np.cos(k)-k*np.sin(k)+b*(k*np.sin(k)-2*(1-np.cos(k)))
        k = brentq(fn, np.pi, 2*np.pi)
    return 4*k*k


def ritz(gamma, returning, n):
    stiffness = np.zeros((n+1, n+1))
    mass = stiffness.copy()
    for i in range(n):
        sl = slice(i,i+2)
        stiffness[sl,sl] += 4*n*np.array([[1,-1],[-1,1]])
        mass[sl,sl] += np.array([[2,1],[1,2]])/(6*n)
    rows = [np.eye(n+1)[0]]
    if np.isinf(gamma):
        rows.append(np.eye(n+1)[-1])
    else:
        stiffness[-1,-1] += gamma
    if returning:
        rows.append(mass.sum(axis=0))
    z = null_space(np.array(rows))
    return eigh(z.T@stiffness@z,z.T@mass@z,eigvals_only=True,
                subset_by_index=[0,0])[0]


if __name__ == '__main__':
    for returning in (False,True):
        prev = 0
        for gamma in (0.,1.,4.,16.,100.,np.inf):
            exact = shooting(gamma,returning)
            lo,hi = [ritz(gamma,returning,n) for n in (100,200)]
            assert prev < exact < hi < lo
            assert abs((lo-exact)/(hi-exact)-4)<.01
            assert (hi-exact)/exact < .0001
            prev = exact
            print('return' if returning else 'free',gamma,
                  'shooting %.8f   Ritz %.8f' % (exact,hi))
