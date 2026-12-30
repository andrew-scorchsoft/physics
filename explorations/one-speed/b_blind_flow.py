"""D268 blind solve: part (c). How a small speed difference runs with distance.

Model: N Dirac fermions (speed c_f) and one real scalar (speed c_b), Yukawa coupling g, one loop.
Log coefficients are found from 4D angular averages, two ways (quadrature, Monte Carlo).
"""
import numpy as np
def fermion_rate(b2):
    """(A_space - A_time): d ln c_f/dl = g^2/(8 pi^2) * this, for c_f = 1, c_b^2 = b2."""
    x, w = np.polynomial.legendre.leggauss(400); th = (x+1)*np.pi/2; w = w*np.pi/2*np.sin(th)**2*2/np.pi
    n0, ns = np.cos(th)**2, np.sin(th)**2; D = 1/(n0+b2*ns)**2
    return 2*np.sum(w*(b2*ns/3 - n0)*D)
def fermion_mc(b2, n=4_000_000):
    q = np.random.default_rng(0).normal(size=(n, 4)); q /= np.linalg.norm(q, axis=1)[:, None]
    n0 = q[:, 0]**2; ns = 1-n0; s = 2*(b2*ns/3-n0)/(n0+b2*ns)**2 - 2*(ns/3-n0)
    return s.mean(), s.std()/n**.5
def boson_rate():
    """Kinetic coefficient of the scalar from one fermion loop, units g^2/(8 pi^2): 2nd derivative of the bubble.
    Bubble = 4 int k.(k+p)/(k^2 (k+p)^2); log coefficient of p^2, by exact shell average."""
    import sympy as sp
    p, u, r = sp.symbols('p u r', positive=True)
    f = (r**2 + r*p*u)/(r**2*(r**2+2*r*p*u+p**2)); s2 = sp.diff(f, p, 2).subs(p, 0)/2
    av = sp.simplify(sp.integrate(sp.simplify(s2)*sp.sqrt(1-u**2), (u, -1, 1))*2/sp.pi*r**4)
    return float(-4*av)      # sign: closed fermion loop adds a positive kinetic term
if __name__ == '__main__':
    for d in (1e-3, 1e-2, .1, .5):
        print('c_b^2-c_f^2=%.3f  quadrature/d %.5f  Monte Carlo/d %.4f +- %.4f  (1/6 = %.5f)' % (d, fermion_rate(1+d)/d, *(np.array(fermion_mc(1+d))/d), 1/6))
    B = boson_rate(); print('scalar kinetic log coefficient in g^2/8pi^2:', B, '(2 expected from the standard anomalous dimension)')
    # d(delta)/dl = -(g^2/4pi^2)(N+1/6) delta,  g^2(l) = g0^2/(1+(2N+3) g0^2 l/8pi^2)
    N, l = 1, np.log(1.22e19/1.0)
    for g0 in (.3, 1., 3.):
        y = 1+(2*N+3)*g0**2*l/(8*np.pi**2)
        print('g0=%.1f: delta(1 GeV)/delta(Planck) = %.3f' % (g0, y**(-2*(N+1/6)/(2*N+3))))
    for lp in (1., .1, .01):
        print('gravity only, rate (l_P/L)^2 delta, a = %5.0f l_P: delta(infinity)/delta(a) = %.5f' % (1/lp, np.exp(-lp**2/2)))
