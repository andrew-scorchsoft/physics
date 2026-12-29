"""Independent check of G13 §J.2 by real Bessel quadrature. No simulated data."""
from fractions import Fraction as Q
from math import factorial
import numpy as np
from scipy.special import roots_legendre, j1, y1
from numpy.polynomial.legendre import legvander, legint, legval

A = ['1 -11.162625 34.121125 -54.2645 47.01 -16.704',
     '1 -9.4855703125 23.463140625 -27.0155703125 13.553 -7.028 15.844 -10.331']


def moments(line):
    a = list(map(Q, line.split()))
    B = 3 * sum(x*sum(Q(1, k+1) for k in range(i)) for i,x in enumerate(a))
    b = [x/B for x in a]

    def P(z):
        p = dp = 0
        for n in reversed(range(1,len(a))):
            p += b[n]
            dp = (p+dp*(z+n-1))/n
            p *= (z+n-1)/n
        return p+b[0], dp

    assert all(P(Q(j,2))[0] == 0 for j in [1, 2, 3])
    assert P(Q(1))[1] == Q(1,3)
    k = -Q(3,8)*P(Q(3,2))[1]
    return B,k,np.array([float(x)/factorial(j) for j,x in enumerate(b)])


def spectral(u,s,integrand,kappa):
    """F upper lip via K1(ix) = (pi/2)(-J1(x) + i Y1(x)).
    For u < 0.25 subtract terms through x^3 including logs, use their
    exact moments and evaluate the small-x remainder on the integration grid.
    """
    q = np.sqrt(u)[:,None]
    x = q*s
    direct = y1(x)+1j*j1(x)
    small = u < .25
    z = x[small]
    h = np.log(.5*z)+np.euler_gamma
    # Remaining Taylor terms after cancellation in 1-F.
    series = np.zeros_like(z,dtype=complex)
    harmonic = 1.
    for n in range(2,20):
        harmonic += 1/n
        term = (-1)**n*(z/2)**(2*n+1)/(factorial(n+1)*factorial(n))
        series += term*(2/np.pi*(h-harmonic-.5/(n+1))+1j)
    direct[small] = series
    D = np.where(small,-kappa*u,1.) - 2*np.pi**2*(direct@integrand)/q[:,0]
    return D.imag/(np.pi*abs(D)**2)


def trial(line,N,M,step):
    B,k,b = moments(line)
    kappa = float(k)*np.sqrt(6.)
    s,ws = roots_legendre(N)
    s = 3*(s+1)
    v = np.pi*s**4/24
    integrand = 3*ws*s**2*np.exp(-v)*np.polynomial.polynomial.polyval(v,b)
    grid = np.r_[0.,2.**np.arange(-40,0),np.arange(1.,625.+step/2,step)]
    x,w = roots_legendre(M)
    half = np.diff(grid)[:,None]/2
    u = grid[:-1,None]+(x+1)*half
    V = legvander(x,M-1)
    W = legval(x,legint(np.eye(M),lbnd=-1)).T
    vals = np.concatenate([spectral(z,s,integrand,kappa)
                           for z in np.array_split(u.ravel(),40)]).reshape(u.shape)
    cumulative = 1/kappa+np.cumsum((vals@w)*half[:,0])
    C = np.r_[1/kappa,cumulative[:-1]][:,None]+half*(vals@np.linalg.solve(V.T,W.T))
    rate = np.sqrt(np.sum(w*half*C*C)/(32*np.pi))
    print('B',B,'kappa/sqrt(6)',k,'nodes',N,M,'step',step,
          'rate',f'{rate:.12f}','C(625)',f'{cumulative[-1]:.3g}')
    assert abs(cumulative[-1])<1e-6
    lo,hi = ((1.259323971,1.259323973) if len(b)==6 else (1.039822804,1.039822806))
    if step == 2.:
        print("Coarse resolution diagnostic, inside enclosure?",lo < rate < hi)
    else:
        assert lo < rate < hi


if __name__ == '__main__':
    for rule in A:
        for args in [(192,16,2.),(256,24,1.),(256,48,.5)]:
            trial(rule,*args)
