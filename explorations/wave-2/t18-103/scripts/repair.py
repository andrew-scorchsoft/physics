"""arXiv:2612.12540: tree-level masses and lowest point of its potential, as printed and with a smaller lambda4.
Fields kept: the three real neutral ones (x, y, z)/sqrt(2). Couplings in our sign convention: l4 -> -l4, a2 -> -a2."""
import numpy as np
from scipy.optimize import minimize
b0 = dict(l1=.124, l2=.75, l3=.4, l4=1., r1=1.7e-5, r2=.75, a1=4.1e-4, a2=-7.5e-3, a3=4.)
vR = 17.; tb = 1.6e-4; v1 = .246/np.sqrt(1 + tb*tb); v2 = v1*tb                # TeV
def quartic(b, x, y, z):
    X, t, R = (x*x + y*y)/2, x*y, z*z/2
    return b['l1']*X*X + (2*b['l2'] + b['l3'])*t*t + 2*b['l4']*X*t + b['r1']*R*R + (b['a1']*X + 2*b['a2']*t + b['a3']*y*y/2)*R
def quad(m, x, y, z): return -m[0]*(x*x + y*y)/2 + 2*m[1]*x*y - m[2]*z*z/2
def setup(b):
    p = np.array([v1, v2, vR]); h = 1e-3*np.maximum(p, 1e-3); E = np.diag(h)
    g = np.array([(quartic(b, *(p + e)) - quartic(b, *(p - e)))/(2*e.max()) for e in E])
    A = np.array([[-v1, 2*v2, 0], [-v2, 2*v1, 0], [0, 0, -vR]]); m = np.linalg.solve(A, -g)
    f = lambda q: quartic(b, *q) + quad(m, *q)
    s = .01; H = np.array([[(f(p + s*a + s*c) - f(p + s*a - s*c) - f(p - s*a + s*c) + f(p - s*a - s*c))/(4*s*s) for a in np.eye(3)] for c in np.eye(3)])
    ev = np.linalg.eigvalsh(H); return m, f, f(p), 1e3*np.sign(ev)*np.sqrt(abs(ev))
if __name__ == '__main__':
    for l4 in (1., .45, .3, 0.):
        b = dict(b0, l4=l4); m, f, V0, mass = setup(b); lim = np.sqrt(b['l1']*(2*b['l2'] + b['l3']))
        rng = np.random.default_rng(0); low = (np.inf, None)
        for k in range(300):
            r = minimize(f, rng.normal(size=3)*[2, 2, 20], method='Nelder-Mead', bounds=[(-200, 200)]*3, options=dict(maxiter=3000, xatol=1e-6, fatol=1e-10))
            if r.fun < low[0]: low = (r.fun, r.x)
        print(f'|lambda4| = {l4}: masses {np.round(mass, 1)} GeV; needs |lambda4| < {lim:.3f}; V at their vacuum {V0:.4f} TeV^4;', 'no floor' if low[0] < -1e5 else f'lowest point found {low[0]:.4f} at {np.round(low[1], 3)} TeV')
    b = b0; m, f, V0, _ = setup(b)
    print('as printed, z = 0, V along (x,y) = s(7,-2)/sqrt(53), s in TeV:', [(s, round(float(f([7*s/53**.5, -2*s/53**.5, 0])), 3)) for s in (.2, .5, 1, 2, 5)], 'against', round(V0, 3))
