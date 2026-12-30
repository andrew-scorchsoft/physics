"""D274. Post-freeze independent spectral sums and infinite-volume checks."""
from math import pi, exp, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.special import i0e
from scipy.optimize import brentq

H = 1.4
c = 1/(4*pi)

def integrate(f):
    return quad(f, 0, 1, epsabs=4e-13, epsrel=3e-12, points=[.5,.9,.99,.999,.9999,.99999], limit=300)[0]

def loop(b):
    # t=x^2/(1-x)^2 near infinity removes the integrable t^-3/2 tail.
    def kernel(x, derivative):
        t = (x/(1-x))**2
        return (2*x/(1-x)**3 * exp(-b*t) * i0e(2*t)**3 *
                (t if derivative else 1))
    return integrate(lambda x: kernel(x, False)), (
        integrate(lambda x: kernel(x, True)) if b else None)

i0 = loop(0)[0]

def pole(s, u):
    i, i2 = loop(s)
    den = 1-u*i
    nu = H**2*i/den - s
    z = 1/(1 + H**2*i2/den**2)
    p = z*(H*i/den)**2
    return nu, z, p

def lattice(n, extended):
    a = np.cos(2*pi*np.arange(n)/n)
    cs = a[:,None,None] + a[None,:,None] + a[None,None,:]
    return 6-2*cs, 4*cs**2/6 if extended else np.ones_like(cs)

def spectra():
    # Momentum-space pole residues and overlaps, no sparse eigenvectors.
    for n in (11,17):
        t, w = lattice(n, True)
        b = [brentq(lambda s:s+nu-.25*np.mean(w/(t+s)), -nu, 5)
             for nu in (-1,-2)]
        z = [1/(1+.25*np.mean(w/(t+s)**2)) for s in b]
        g = sqrt(z[0]*z[1])*(1+.25*np.mean(w/(t+b[0])/(t+b[1])))
        W = (b[1]-b[0])/2 - 3*sqrt(1-g*g)
        print('shell', n, b, z, 'overlap', g, 'floor', W)
        assert W > .2 and max(b) < 3
    for u, v in [(2.2,.15), (0.,-2.), (0.,.30)]:
        s = brentq(lambda b: pole(b,u)[0]-v, .001, 4)
        _, z, p = pole(s,u)
        d = (.3-v)*z+u*p
        print('continuum of momenta', u, v, 'B Z d -d/B', s,z,d,-d/s)
        for n in [24, 48, 96]:
            t, _ = lattice(n, False)
            f = lambda b: np.mean(1/(t+b))
            b = brentq(lambda b: b+v-H**2*f(b)/(1-u*f(b)), .001, 4)
            print('  box', n, 'B error', b-s)
        assert abs(s-b)<1e-10

def flow():
    print('Watson loop', i0, 'critical detuning at U=0', H**2*i0)
    assert abs(i0-.252731009858663)<1e-12
    for u in (0., 2.2):
        den = 1-u*i0
        vc = H**2*i0/den
        alpha = H**2*c/den**2
        coeff = .30-vc + u*(H*i0/den)**2
        print('U, vc, alpha, moving d/sqrt(B) limit', u,vc,alpha,2*coeff/alpha)
        print('k, detuning/k, d/k, d/B, quartic/k, subtracted/k^', 2 if u else 3)
        for k in (.1, .03, .01, .003, .001, .0003, .0001, .00003, .00001):
            b = k*k
            v,z,p = pole(b,u)
            d = (.30-v)*z + u*p
            i,i2 = loop(b)
            # Quartic on top of the scaled control. The counterterm is fixed
            # at threshold for this U, not fitted at the measured B.
            diff = -2*b*i+b*b*i2
            shift = u*(i-i0)*(2-u*(i+i0))/den**2
            q = H**2*z/(1-u*i)**2
            print('%.2g %.9g %.9g %.9g %.9g %.9g' %
                  (k,(vc-v)/k,d/k,d/b,q*(1+diff)/k,
                   q*(diff+(shift if u else 0))/k**(2 if u else 3)))
        assert abs((vc-v)/k/alpha-1)<.001
        assert abs(d/k/(2*coeff/alpha)-1)<.001
        assert abs(q/k/(2/c)-1)<.001
        if u==0:
            assert abs((vc-v)*z/b-2)<.001
            assert abs(q*diff/k**3/(-4*i0/c)-1)<.001
        else:
            assert abs(q*(diff+shift)/k**2 + 4*u/den)<.001
if __name__ == '__main__':
    spectra()
    flow()
