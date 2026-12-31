"""Nonforward SWY disk spectral calibration, not an instanton estimate."""
import numpy as np
import mpmath as mp
from scipy.special import roots_legendre, gammaln

mp.mp.dps = 65

def disk(s, h):
    t = -h
    u = h-s
    def ordered(a, b):
        return mp.gamma(-a)*mp.gamma(-b)/mp.gamma(1-a-b)
    return -(s**2+t**2+u**2)*(ordered(s,t)+ordered(s,u)+ordered(t,u))/(2*mp.pi**2)


def nodes(m, eps, h):
    zz = [1j*eps*j for j in range(1,m+2)]
    return sum(disk(z,h)/mp.fprod(z-w for w in zz if w != z) for z in zz)


def spectral(m, eps, h):
    n = np.arange(1,80001.,2)
    # Stable product at even very large n.
    prod = np.exp(gammaln(n-h)-gammaln(n)-gammaln(1-h))
    d = (n*n+h*h+(n-h)**2)*prod/(np.pi**2*n)
    a = np.ones(len(n),complex)
    b = a.copy()
    for i in range(1,m+2):
        a /= n-1j*eps*i
        b /= n-h+1j*eps*i
    return d @ (a+b)


def run():
    for n in range(1,17):
        for h in map(mp.mpf,('.002','.06','.39')):
            d = (n*n+h*h+(n-h)**2)/(mp.pi**2*n)*mp.fprod(1-h/j for j in range(1,n))
            e = mp.mpf('1e-27')
            assert abs(e*disk(n-e,h) - (n%2)*d)<mp.mpf('1e-23')
    x, w = roots_legendre(8)
    w *= (1-x*x)**6
    w /= w.sum()
    for m,target in [(2,.5),(4,np.pi**2/24)]:
        bound = 2*(1+2**(m+1))/(np.pi**2*(m-1)*79999**(m-1))
        for eps in [.03,.006,.0004]:
            # χ≡1 on all disk poles for C=5 and this epsilon range.
            hs = eps*(3+x)/2
            direct = w @ np.array([complex(nodes(m,mp.mpf(eps),mp.mpf(h))) for h in hs])
            spec = w @ np.array([spectral(m,eps,h) for h in hs])
            assert abs(direct-spec)<bound+3e-11, (direct,spec)
            print(m,eps,direct,abs(direct-spec),bound)
        eu = mp.mpf('1e-7')
        assert abs(nodes(m,eu,eu*mp.mpf('1.4'))-target)<mp.mpf('1e-6')
    print("Odd-level residues, even zeros, direct five/three-node disk and limits pass")


if __name__=='__main__':
    run()
