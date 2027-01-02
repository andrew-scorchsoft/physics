"""Exact local D419 normal insertions and numerical finite-part cross-checks."""
from itertools import product

import mpmath as mp
import sympy as s


def algebra():
    weights = [v for v in product([1, -1], repeat=3) if v[0]*v[1]*v[2] == 1]
    for axis, sign in product(range(3), [1, -1]):
        exponents = [(sign*v[axis]-1)//2 for v in weights]
        assert sorted(exponents) == [-1, -1, 0, 0]
    a, b = s.symbols('a b', positive=True)
    mu = 1+(b-a)/(1+a)
    assert s.simplify(mu**2*(1+a)**2/(1+b)**2-1) == 0
    g = (a+b)/(2*(b-a))
    assert s.simplify(s.diff(g/b, a)-s.diff(g/a, b)-2/(b-a)**2) == 0
    v = s.symbols('v', real=True)
    form = g.subs({a: s.cos(v), b: s.sin(v)})*(-s.sin(v)/s.cos(v)+s.cos(v)/s.sin(v))
    assert s.trigsimp(s.cancel(s.expand_trig(form+1+1/s.sin(2*v)))) == 0
    k, d = s.symbols('k d', positive=True)
    angular = s.pi*(1/k**2-1/d**2)*k*d**2/(k+d)
    assert s.simplify(-s.pi-angular+s.pi*d/k) == 0


def numerical():
    mp.mp.dps = 50
    pi, sin, cos = mp.pi, mp.sin, mp.cos
    for q in map(mp.mpf, ['.1', '.4', '.8']):
        # Pair +/- t on each of the two arcs to evaluate the PV.
        def paired(t):
            f = lambda u: (1+u)/(2*u*(1-u))
            return -f(t)-f(-t)
        shift = 2*mp.quad(paired, [0, q])
        assert abs(shift+2*mp.log((1+q)/(1-q))) < mp.mpf('1e-44')
    for rx, ry in [(1, 1), (2, 3), (3, 1)]:
        def integrand(v):
            # Circle principal value of the csc contribution vanishes under reflection.
            g = sin(v)**2/rx**2+cos(v)**2/ry**2
            return -1-cos(v)**2*(1/mp.mpf(rx)**2-1/mp.mpf(ry)**2)/g
        angular = mp.quad(integrand, [0, pi/4, 3*pi/4, pi])
        # Under X=rx sin(v), subtract the divergent cot term explicitly.
        low = mp.mpf('1e-13')
        horiz = (2*mp.mpf(ry)/rx)*(mp.quad(lambda v: mp.cot(v)**2,
                                             [low, mp.mpf('1e-7'), 1, pi/2])
                                    -1/sin(low))
        assert abs(angular+pi*ry/rx) < mp.mpf('1e-44')
        assert abs(angular-horiz) < mp.mpf('1e-12')
        print('X,Y axes', rx, ry, 'vertical and horizontal', mp.nstr(angular, 12),
              mp.nstr(horiz, 12))


if __name__ == '__main__':
    algebra()
    numerical()
if __name__ == '__main__':
    delta, b, t, u = s.symbols('delta b t u', positive=True)
    a = delta*b
    one = 2*b/a*(1/(b-a)-1/(b-a/4))
    pair = ((1+a)/(1+b))**2*(a*t-b)*(a*u-b)/(2*a**2*(t-1)*(u-1))
    meas = a/(s.pi**2*s.sqrt(t*u)*(1+a*t)*(1+a*u))
    limit = s.limit(one*pair*meas*delta,delta,0)
    assert s.simplify(limit*4*s.pi**2*(1+b)**2*s.sqrt(t*u)*(t-1)*(u-1)-3)==0
    patch = mp.quad(lambda v:1/mp.sqrt(v)/(v-1),[2,3])**2/(8*mp.pi**2)
    assert abs(patch-mp.mpf('0.002516920530879234')) < mp.mpf('1e-18')
    print("Bare mixed corner, compact subregion", mp.nstr(patch,19))
