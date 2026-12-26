"""The four-line rule l1 >= 0, r1 >= 0, r1 + r2 >= 0, r1 + 2 r2 >= 0, called necessary in arXiv:1604.06987v3 (its section 3).
It never mentions l2, l3 or l4, so on its own it can't promise a floor.
arXiv:2506.09319v2 (JCAP 11 (2025) 034), eq. (5.8): "the following constraints ensure this potential is bounded from below".
Part 1, exact: a point inside every printed limit on the quartic couplings, (5.5)-(5.9) and (5.11), whose potential has no floor.
It is NOT inside eq. (5.4), 0 <= mu_i^2 <= 4 pi v_h^2, a limit on the mass terms: see mu3sq(). It also needs kappa2 < 0.
Part 2, an estimate only: how many of the 19,813 scanned points in its Fig. 1 could have no floor. The points themselves are not
published with the paper, so we read the spread of each coupling off the violin plot and treat the couplings as unrelated."""
import numpy as np
from fractions import Fraction as F
from exact import M, V4
O = M((0, 0), (0, 0))
# l1 is not free there: l1 = 0.129 + a1/(4 r1) as printed in eq. (3.20); with a1^2 (which the mass matrix gives) it is smaller still
def point():
    a1, r1 = F('0.1'), F('0.3')
    c = dict(a1=a1, r1=r1, r2=F('0.2'), r3=F('1.2'), r4=F('0.4'), a2=F('0.1'), a3=F('0.6'), l2=F('0.05'), l3=F('0.1'), l4=F('0.5'))
    c['l1'] = F('0.129') + a1/(4*r1); return c
def mu3sq(c, vR=10000, vh=246):
    """mu3^2 in GeV^2 from the vacuum condition for v_R, printed sign convention, dropping terms of order kappa2/kappa1 = 1e-3."""
    return -(c['r1']*vR**2 + c['a1']*F(vh)**2/2)
def limits(c):
    """Limits (5.5)-(5.9) and (5.11), on the quartic couplings only."""
    pi = F(314159, 100000); g = lambda k: c[k]          # pi rounded down, so every upper limit is taken a little too strictly
    r2pi = 2*F(1414, 1000)*pi
    return all([all(0 < c[k] for k in c), all(g(k) <= F(1, 5)*pi for k in ('a1', 'a2', 'a3')), g('r1') + g('r2') >= 0, g('r1') + 2*g('r2') >= 0,
        g('r3') > 2*g('r1'), g('l1') < 4*pi/3, g('l1') + 4*g('l2') + g('l3') < 4*pi, g('l1') - 4*g('l2') + 2*g('l3') < 4*pi, g('l4') < 4*pi/3,
        g('a1') + g('a3') < 8*pi, g('r1') < 4*pi/3, g('r1') + g('r2') < 2*pi, g('r2') < r2pi, g('r3') < 8*pi, g('r4') < r2pi])
QUANTILES = {"a1": [0, 0.077, 0.118, 0.151, 0.181, 0.208, 0.236, 0.263, 0.291, 0.319, 0.349, 0.379, 0.412, 0.447, 0.486, 0.529, 0.579, 0.638, 0.715, 0.835, 1.52],
    "r1": [0.036, 0.154, 0.183, 0.203, 0.22, 0.235, 0.249, 0.261, 0.273, 0.285, 0.297, 0.309, 0.322, 0.335, 0.348, 0.362, 0.377, 0.392, 0.409, 0.427, 0.492],
    "l2": [0, 0.011, 0.027, 0.042, 0.056, 0.071, 0.087, 0.103, 0.12, 0.137, 0.155, 0.175, 0.196, 0.218, 0.242, 0.268, 0.298, 0.333, 0.375, 0.434, 0.696],
    "l3": [0, 0.024, 0.06, 0.093, 0.124, 0.157, 0.19, 0.225, 0.261, 0.3, 0.34, 0.381, 0.425, 0.472, 0.525, 0.582, 0.646, 0.721, 0.813, 0.937, 1.507],
    "l4": [0, 0.015, 0.036, 0.055, 0.074, 0.093, 0.113, 0.133, 0.154, 0.176, 0.198, 0.222, 0.248, 0.275, 0.304, 0.335, 0.37, 0.413, 0.464, 0.536, 0.853]}
def point2312():
    """arXiv:2312.11045 (PTEP 2024, 033B04), scan box eq. (54): l2, l3, l4 in [-10, 10], tan beta in [1.2, 30], M_H2+ up to 20 TeV,
    with l1 fixed by the Higgs mass. Returns couplings and l1 bounds at tan beta = 30, l2 = l3 = 1/5, l4 = -1, M_H2+ = 20 TeV."""
    cs, l2, l3, l4 = F(30, 901), F(1, 5), F(1, 5), F(-1); h = (F(12538, 24600))**2; k = 2*l2 + l3
    tree = h/2 - 4*cs*cs*k - 4*cs*l4; c2 = (2*F(1, 901) - 1)**3
    heavy = -4*F(246, 1000)**2*c2*(2*cs*k + l4)**2/(2*F(20)**2)
    return dict(l1=tree + heavy, l2=l2, l3=l3, l4=l4), cs
def frac2312(n=400000, seed=2):
    """Share of the printed box with no floor, among points drawn evenly that pass the short rule and the unitarity limits."""
    g = np.random.default_rng(seed); l2, l3, l4 = g.uniform(-10, 10, (3, n)); tb = g.uniform(1.2, 30, n); m = g.uniform(1, 20, n)
    c = 1/np.sqrt(1 + tb*tb); s = tb*c; k = 2*l2 + l3; q = 4*np.pi
    l1 = .5*(125.38/246)**2 - 4*c*c*s*s*k - 4*c*s*l4 - 4*.246**2*(2*c*c - 1)**3*(2*c*s*k + l4)**2/(2*m*m)
    ok = (l1 >= 0) & (l1 < q/3) & (l1 + 4*l2 + 2*l3 < q) & (l1 - 4*l2 + 2*l3 < q) & (l4 < q/3); a, e = l1[ok], np.linspace(0, 1, 101)[:, None]
    # lowest over the phase w of the bidoublet: cos w = y in [-1, 1]
    low = np.full(ok.sum(), np.inf)
    for y in np.linspace(-1, 1, 41): low = np.minimum(low, (a + (2*l2[ok]*(2*y*y - 1) + l3[ok])*e*e + 2*l4[ok]*e*y).min(0))
    return ok.sum(), np.mean(low < 0)
if __name__ == '__main__':
    c = point(); v = V4(c, M((1, 0), (0, -1)), O, O)
    print('2506.09319 couplings', {k: str(x) for k, x in c.items()}); print('inside every printed limit on the quartic couplings:', limits(c), '  V4 at diag(1,-1), no triplets =', v, '=', float(v))
    print('but not inside eq. (5.4): mu3^2 = %.2g GeV^2 at v_R = 10 TeV, printed range 0 to %.2g' % (mu3sq(c), 4*np.pi*246**2))
    g = np.random.default_rng(1); n = 400000; q = np.linspace(0, 1, 21)
    s = {k: np.interp(g.random(n), q, t) for k, t in QUANTILES.items()}
    for name, l1 in (('l1 = 0.129 + a1/(4 r1), as printed', .129 + s['a1']/(4*s['r1'])), ('l1 = 0.129 + a1^2/(4 r1), as the mass matrix gives', .129 + s['a1']**2/(4*s['r1']))):
        k = 2*s['l2'] + s['l3']                         # lowest of l1 + k t^2 - 2 l4 t over t in [0, 1]
        t = np.minimum(1, s['l4']/np.maximum(k, 1e-12)); print(f'{name}: about {np.mean(l1 + k*t*t - 2*s["l4"]*t < 0):.0%} of points with no floor (couplings treated as unrelated)')
    c, cs = point2312(); v = V4(c, M((1, 0), (0, 1)), O, O); print('2312.11045 couplings: l1 =', float(c['l1']), 'l2 = l3 = 1/5, l4 = -1; V4 at diag(1,1) =', float(v))
    print('2312.11045 printed box: of %d points passing the short rule and the unitarity limits, %.0f%% have no floor' % (lambda t: (t[0], 100*t[1]))(frac2312()))
