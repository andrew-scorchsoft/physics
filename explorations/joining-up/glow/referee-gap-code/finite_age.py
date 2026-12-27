"""Trace-only Newton pull, F = 4 pi G/Q^2 used only for 1/L < Q < 1/l (l = 52 um, L = 1 m).
Energy density of scalar pairs with total energy up to K in the cosmic frame.  First by formula, then the
kick integral by brute force (exact kinematics) to check the factor (pi/2)(2 ln)^2."""
import numpy as np
from numpy.polynomial.legendre import leggauss
MP, hbc, hb = 1.22089e28, 1.97327e-7, 6.58212e-16      # eV, eV m, eV s
G = 1/MP**2; T0 = 13.8e9*3.156e7/hb; l, L = 52e-6/hbc, 1/hbc
eVcm3 = lambda e4: e4/(hbc*100)**3                      # eV^4 -> eV/cm^3
c, w = leggauss(300)
def Phi_X2(y, contact=1):
    """phase space x |X|^2 / m^4 at M = y m, one real scalar, near-null kicks"""
    b2 = 1 - 4/y**2
    X = 4*4/(y*y*(1 - b2*c*c)) - 2*contact
    return .5*np.sqrt(b2)/(8*np.pi)*(w@X**2)/2
def lam(y, m, l=l, L=L):
    return .5*(np.pi/2)*(4*np.pi*G)**2*(2*np.log(L/l))**2/(2*np.pi)**4*m**4*Phi_X2(y)
def eps(m, K, ymax=1e9, T=T0, **k):
    ys = np.geomspace(2 + 1e-9, min(K/m, ymax), 400)
    out = []
    for y in ys:                                       # int d^3P (P0 dP0 -> dM^2/2) with sqrt(k^2+M^2) < K
        out.append(4*np.pi/3*max(K*K - (y*m)**2, 0)**1.5 * lam(y, m, **k)*y*m*m)
    return T*np.trapezoid(out, ys)/(2*np.pi)**4
def solve(m, cap, **k):
    a, b = np.log(2.0001*m), np.log(1e8*m)
    for _ in range(60):
        h = (a + b)/2
        if eVcm3(eps(m, np.exp(h), **k)) > cap: b = h
        else: a = h
    return np.exp(a)
if __name__ == '__main__':
    # brute-force check: exact kinematics, moderately small Q/m, one mass M
    rng = np.random.default_rng(3); y = 2.6; q0, q1 = .01, .05
    N = 200000; u = np.exp(rng.uniform(2*np.log(q0), 2*np.log(q1), (2, N))); M = y
    e1 = (M*M + u[1] - u[0])/(2*M); k = np.sqrt(e1**2 + u[0])
    jac = 4*np.pi*k/2/(2*M)
    cc = rng.uniform(-1, 1, N); qq = np.sqrt(M*M/4 - 1)
    d1 = u[0] + e1*M - 2*qq*k*cc; d2 = u[0] + e1*M + 2*qq*k*cc
    X = 4*(1/d1 + 1/d2) - 2
    mc = np.mean(jac*X**2)*(2*np.log(q1/q0))**2*.5*2*qq/M/(8*np.pi)
    print('brute force / formula at M=2.6m:', mc/((np.pi/2)*(2*np.log(q1/q0))**2*Phi_X2(y)))
    J = 1e-17*6.2415e18/1e6
    print('budget 1e-17 J/m^3 = %.2e eV/cm^3' % J)
    for name, m in (('electron mass', 5.11e5), ('neutral pion', 1.35e8)):
        for cap in (J, 5.8e-7, 100*J):
            for ym in (4, 1e9):
                K = solve(m, cap, ymax=ym)
                print(f'  {name:14s} budget {cap:.1e} eV/cm^3, M<{ym:g} m: K={K:.2e} eV, K/m={K/m:.1f}, kick boost (K/2)/Q = {K/2*l:.1e} (52 um)  {K/2*L:.1e} (1 m)')
    print('electron pairs: energy density at K = 40 MeV .. 10 GeV (eV/cm^3)', [f'{eVcm3(eps(5.11e5, K)):.1e}' for K in (4e7, 1e8, 3e8, 1e9, 1e10)])
    print('formation time K/Q^2 at K=0.3 GeV: 52 um %.1e s, 1 m %.1e s; age 4.4e17 s' % (3e8*l*l*hb, 3e8*L*L*hb))
    print('exactly relativistic, finite age only (need K/Q^2 < T): overshoot of budget, M < 4 m only')
    for T, tn in ((T0, 'age'), (T0/42, '100 Mpc'), (T0/4.2e5, '10 kpc')):
        for Lm in (1e-3, 1.):
            K = T/(Lm/hbc)**2
            for name, m in (('electron', 5.11e5), ('pion', 1.35e8)):
                e = eVcm3(eps(m, K, ymax=4, L=Lm/hbc))
                print(f'  coherent for {tn:8s} kicks 52um-{Lm:g} m  Kmax={K:.1e} eV  {name:8s} log10(overshoot)={np.log10(e/J):.0f}; vs critical density 5e3 eV/cm^3: {np.log10(e/5e3):.0f}')
