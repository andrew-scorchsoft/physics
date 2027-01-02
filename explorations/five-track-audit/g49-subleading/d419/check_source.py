"""D419. Projected bare current and mixed-pole tests. No full amplitude inferred."""
from itertools import product

import mpmath as mp
import sympy as sp


def check_charges():
    """Twice the five spin charges followed by twice the phi charge."""
    flavours = [x for x in product((1, -1), repeat=3) if x[0]*x[1]*x[2] == 1]
    top, bottom = (0, -2, 0, 0, 0, -2), (0, 2, 0, 0, 0, -2)
    w, pco = (1, -1, 0, 0, 0, -2), (-2, 0, 0, 0, 0, 2)
    theta = [(1, 1, *n, -1) for n in flavours]

    def pole4(a, b):
        return sum(x*y for x, y in zip(a[:5], b[:5]))-a[5]*b[5]

    def total(states):
        return tuple(map(sum, zip(*states)))

    for B, n in enumerate(flavours):
        lam, mu = (1, -1, *(-j for j in n), -1), (0, 0, *n, -1)
        assert total([w, lam, mu, top, *theta, pco, pco, pco]) == (0,)*5+(-4,)
        assert total([w, lam, mu, bottom, pco]) == (0,)*5+(-4,)
        assert [pole4(lam, v) for v in (w, top, bottom, mu, pco)] == [0, 0, -4, -4, 0]
        assert [pole4(pco, v) for v in (w, mu, top, pco)] == [2, 2, 4, 0]
        for A, t in enumerate(theta):
            assert [pole4(t, v) for v in (w, top, pco, lam, mu)] == [
                -2, -4, 0, -4*(A == B), 4*(A == B)-2]
            assert all(pole4(t, u) == 0 for u in theta if u != t)
    # Crossed bottom at k2 with opposite sign in plane one.
    current2 = (2, -2, 0, 0, 0, 0)
    assert all(pole4(t, current2) == 0 for t in theta)


def check_pv():
    """Finite PV tests in both orders. Subtract the diagonal analytically."""
    pi, log = mp.pi, mp.log
    for v in map(mp.mpf, ['0.04', '0.6', '1', '3.25', '125']):
        # u=t². PV against 1/(v-t²) of a constant is zero.
        smooth = lambda t: 2/(pi*(1+v)*(1+t*t))
        assert abs(mp.quad(smooth, [0, 1, mp.inf])-1/(1+v)) < mp.mpf('1e-42')
        # Reverse the integrations, resolving the internal logarithm.
        F = lambda x: 2*log(abs(v-x*x))/(pi*(1+x*x))
        assert abs(mp.quad(F, [0, mp.sqrt(v), mp.inf])-log(1+v)) < mp.mpf('1e-40')
        # Omit a truly finite equal multiplicative interval around the pole.
        d = mp.mpf('1e-6')
        l, r = mp.sqrt(v)*mp.exp(-d), mp.sqrt(v)*mp.exp(d)
        raw = lambda t: 2/(pi*(1+t*t)*(v-t*t))
        answer = mp.quad(raw, [0, l])+mp.quad(raw, [r, mp.inf])
        exact = (1-2*(mp.atan(r)-mp.atan(l))/pi)/(1+v)
        assert abs(answer-exact) < mp.mpf('1e-37')


def check_cuts():
    pi, log, exp = mp.pi, mp.log, mp.exp
    # Distribution of the latest of all four arc insertions.
    t = mp.quad(lambda y: 1-(1-2*mp.atan(exp(-y/2))/pi)**4, [0, 2, 10, 50, 180])
    s = mp.quad(lambda x: -8*x**3*log(mp.tan(pi*(1-x)/2)), [mp.mpf('.5'), 1])
    assert abs(t-s) < mp.mpf('1e-35')
    assert abs(t-mp.mpf('3.177510969414239596182416627446873')) < mp.mpf('1e-32')
    print('One endpoint, max profile:', mp.nstr(t, 32))
    # A second profile C'=max(1,u_i)*exp(sum_i u_i/(1+u_i)^2).
    delta = 4*mp.quad(lambda x: (mp.sin(x)*mp.cos(x))**2*2/pi, [0, pi/2])
    assert abs(delta-mp.mpf('.5')) < mp.mpf('1e-43')
    # Compact-change test with the D356 Vandermonde profile.
    moment = lambda j: sp.binomial(2*j, j)/4**j
    det = sp.Matrix(4, 4, lambda i, j: moment(i+j+1)-moment(i+j+2)).det()
    assert 24*det == sp.Rational(3, 2**33)
    # D371 two-open regulator and contact sign.
    for p in map(mp.mpf, ['1.9', '2.8', '4.25']):
        a = mp.mpf('0.13')
        integrand = lambda y: (exp(-a*y)*(1-exp(-y))**(-2*a)
                               *mp.tanh(y/4)**p)
        exact = 2*4**(-2*a)*mp.beta((1+p)/2-a, 2*a)
        assert abs(mp.quad(integrand, [0, 1, 12, mp.inf])-exact) < mp.mpf('1e-40')
        a = mp.mpf('1e-20')
        finite = 2*4**(-2*a)*mp.beta((1+p)/2-a, 2*a)-1/a
        target = 2*(mp.digamma(mp.mpf('.5'))-mp.digamma((1+p)/2))
        assert abs(finite-target) < mp.mpf('1e-18')


def check_sources():
    # Nonsoft complex angle. Keep the two-top coefficient independent.
    t = (-3+sp.I*sp.sqrt(7))/6
    u = sp.conjugate(t)
    assert 1+t+u == 0 and t*u != 0
    weight = sp.simplify(1/(1+t**2+u**2))
    assert 10*weight-9 == 0 and 20*(1-weight) == 2
    # w, bar w independent in the complexified NS integration.
    a, b, c, d, tL, tR, f, z = sp.symbols('a b c d t_L t_R f z')
    w, bar = sp.Matrix([a, b]), sp.Matrix([[c, d]])
    J = sp.Matrix([[1, 2], [3, -1]])
    K = sp.Matrix([[4, -3], [1, -4]])
    dot = (J*K).trace()/2
    r, W = (bar*w)[0], (bar*J*w)[0]
    u, v = w+f*tR*J*w, bar+f*tL*bar*J
    Y = u.row_join(sp.Matrix([[0, -1], [1, 0]])*v.T)
    deriv = lambda poly: sp.diff(poly, f).subs(f, 0).expand()
    D = tR+tL
    assert deriv(Y.det()**4) == (4*r**3*D*W).expand()
    assert deriv((-z*(v*u))[0]) == (-z*D*W).expand()
    assert deriv((v*K*u)[0]).subs({a: 1, b: 0, c: 1, d: 0}) + \
        deriv((v*K*u)[0]).subs({a: 0, b: 1, c: 0, d: 1}) == sp.expand(2*D*dot)
    assert J.trace() == 0
    aH, odd, eps1, eps2 = -D, 4*D, D/2, sp.Symbol("eps_two_top")
    I = -3*aH-odd+20*(1-z)*eps1+(10*z-9)*eps2
    assert sp.expand(I.subs(z, weight)) == 0
    assert sp.expand(I) != 0
    # Additional algebraic check of the Ward-specialised model only.
    I, eps2 = I.subs(eps2, D), D
    assert sp.expand(I) == 0
    assert sp.expand(I+odd) != 0
    assert sp.expand(2*aH+(2*odd+6*eps2)/7) == 0
    assert sp.expand(2*aH+(2*odd+10*eps2)/9) == 0


if __name__ == '__main__':
    mp.mp.dps = 55
    check_charges()
    check_pv()
    check_cuts()
    check_sources()
    print('Projected current, principal value, two regulator checks, endpoint signs and moments passed.')
