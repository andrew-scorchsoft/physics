"""Blind referee check for k10, written before REPORT.md was opened.

Source: arXiv:2501.02632, eq. (6.12). With x = 4 exp(-l_i/2), y = 4 exp(-l_f/2),
z = 4 exp(-l/2), the source's I_4 (one density rho_0) has the closed form
    int dnu nu sinh(pi nu) K(x)K(y)K(z)^2 = (pi^2/4) K_0((x+y) cosh(u/2)),
and the measure on the once-round length u becomes (up to a constant)
    mu(u) = coth(u/2) sinh(u/2)^(2D) int_0^inf d eta Q(cosh(u/2) cosh(eta))^2,
    Q(c)  = int dx x^(D-1) e^(-x c) psi(x),  psi = sum_i e^(-beta E_i) K_{2 i s_i}(x),
which is >= 0 for ANY list of energies when the two asymptotic states are equal.
"""
import numpy as np
from scipy.special import k0, gamma, kv
from scipy.integrate import quad

D = 2.0            # observer's Delta_O
T = np.arange(0, 95, 0.02)          # t-grid for K_{i nu}
LX = np.arange(-75, 4.5, 0.03)      # ln x grid
X = np.exp(LX)


def Kcos(weights_cos):              # int dt e^{-x cosh t} f(t), trapezoid
    f = weights_cos.copy(); f[0] *= .5
    out = np.empty_like(X)
    for a in range(0, len(X), 200):
        with np.errstate(over='ignore'):
            out[a:a+200] = np.exp(-X[a:a+200, None]*np.cosh(T)[None]) @ f*0.02
    return out


def psi_discrete(s, beta):          # s may be imaginary (E<0)
    s = np.asarray(s, complex)
    return Kcos((np.exp(-beta*s**2/2)[:, None]*np.cos(2*s[:, None]*T)).sum(0).real)


def psi_disc(beta):                 # leading density s sinh(2 pi s)
    s = np.linspace(0, 14, 4001); ds = s[1]
    w = s*np.sinh(2*np.pi*s)*np.exp(-beta*s**2/2)*ds
    return Kcos(np.array([np.dot(w, np.cos(2*s*t)) for t in T]))


class Mu:
    def __init__(self, psi):
        self.lc = np.arange(0, 70, 0.02)
        with np.errstate(over='ignore'):
            self.q = np.array([np.dot(X**D*np.exp(-X*c), psi)*0.03 for c in np.exp(self.lc)])

    def __call__(self, u):
        eta = np.arange(0, 22, 0.02); w = np.full(len(eta), .02); w[0] = .01
        lc = np.log(np.cosh(u/2)) + np.log(np.cosh(eta))
        # interpolate the slowly varying c^D Q
        v = np.interp(lc, self.lc, self.q*np.exp(D*self.lc))*np.exp(-D*lc)
        return np.dot(w, v**2)*np.sinh(u/2)**(2*D)/np.tanh(u/2)


def G(x):                           # Legendre Q_1(x - i0): Delta = 2, up to a constant
    x = np.asarray(x, float)
    big = x > 50
    xs = np.where(big, 2., x)
    r = xs/2*np.log(np.abs((1+xs)/(1-xs))) - 1 + 1j*np.pi/2*xs*(xs < 1)
    return np.where(big, 1/(3*np.where(big, x, 1.)**2), r)


def F(ug, mg, L, t1):               # winding sum, cos(t2) = eps, L = ln(2/(eps cos t1))
    du = ug[1]-ug[0]; tot = 0
    eps = 2*np.exp(-L)/np.cos(t1)
    for n in range(1, int((L+12)/ug[0])+2):
        m = n*ug < L+12
        if not m.any(): break
        tot += 2*np.sum(mg[m]*G(np.sin(t1)*np.sqrt(1-eps**2)+np.cosh(n*ug[m])*eps*np.cos(t1)))*du
    return tot


if __name__ == '__main__':
    print('A. closed form of I_4')
    import mpmath as mp
    for x, y, z in [(1., .7, .5), (.3, 2., 1.2)]:
        a = mp.quad(lambda n: n*mp.sinh(mp.pi*n)*(mp.besselk(1j*n, x)*mp.besselk(1j*n, y)*mp.besselk(1j*n, z)**2).real, [0, 2, 5, 10, 18])
        print('  ', mp.nstr(a, 10), np.pi**2/4*k0((x+y)*np.sqrt(1+z*z/x/y)))
    t1 = 0.3; g0 = G(np.array(np.sin(t1)))
    print('B. g0 =', g0)
    print('C. disc density, beta=1: slope dF/dL against 2 g0 int mu/u')
    mu = Mu(psi_disc(1.0)); ug = np.arange(0.01, 40, 0.01)
    mg = np.array([mu(u) for u in ug]); mg /= mg.sum()*.01
    M = np.sum(mg/ug)*.01
    print('   min mu', mg.min(), ' mu(5,10,20)', mg[499], mg[999], mg[1999], ' small-u power', np.log(mg[9]/mg[4])/np.log(2), ' int mu/u', M)
    for L in (10, 15, 20, 25):
        d = (F(ug, mg, L+5, t1)-F(ug, mg, L-2.5, t1))/(2*g0*M)/7.5; print('   L', L, np.round(d, 4))
    rng = np.random.default_rng(1)
    s = np.sort(rng.uniform(.5, 4, 8))
    print('D. eight positive levels: plateau and L log L'); mu = Mu(psi_discrete(s, 1.0))
    ug = np.arange(0.02, 100, 0.02); mg = np.array([mu(u) for u in ug])
    P = sum(np.exp(-x*x)*np.pi/(2*x*np.sinh(2*np.pi*x))/2*abs(gamma(D+2j*x))**2/gamma(2*D)*2**(2*D-2)*gamma(D)**2 for x in s)
    print('   min mu', mg.min(), ' mean mu over 40<u<90', mg[2000:4500].mean(), ' predicted P', P)
    Ls = np.array([15, 30, 45, 60, 75, 85.]); Fs = np.array([F(ug, mg, L, t1) for L in Ls])
    for L, f in zip(Ls, Fs): print('   L', L, ' F/(2 g0 P L) =', f/(2*g0*P*L), ' ln L', np.log(L))
    print('E. one level with E<0 (s = 0.2 i) added: F grows like e^(2 kappa L), predicted rate 0.4')
    mu = Mu(psi_discrete(np.append(s.astype(complex), .2j), 1.0)); ug = np.arange(0.02, 60, .02)
    mg = np.array([mu(u) for u in ug]); f = [F(ug, mg, L, t1) for L in (30, 40, 45)]
    print('   d ln|F|/dL', np.log(abs(f[1]/f[0]))/10, np.log(abs(f[2]/f[1]))/5)
