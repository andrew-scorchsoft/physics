"""D259 track B. Same total energy, different internal frequency: does the outside field know?
Classical 3+1 theory, h=1:  L = (d phi)^2/2 + |d chi|^2 - (phi^2+mu^2)|chi|^2 - lam |chi|^4,
chi = e^{-i w t} u(r)/sqrt 2, phi(inf)=f=1. mu=0: scale symmetric, broken only by phi(inf).
mu>0: control, the matter has its own scale.
  phi''+2phi'/r = phi u^2,   u''+2u'/r = (phi^2+mu^2-w^2)u + lam u^3.
Shoot with phi(0)=1 (allowed by rescaling), then rescale to phi(inf)=1. Outside the cloud phi = f - q/r exactly.
Energy: M = 4 pi int r^2 [phi'^2/2 + u'^2/2 + (w^2+phi^2+mu^2)u^2/2 + lam u^4/4]."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

def rhs(r, y, w2, lam, mu2):
    p, dp, u, du = y[:4]; r2 = r*r; u2 = u*u
    return [dp, p*u2-2*dp/r, du, (p*p+mu2-w2)*u+lam*u*u2-2*du/r,
            r2*u2, r2*(dp*dp/2+du*du/2+(w2+p*p+mu2)*u2/2+lam*u2*u2/4)]
def run(w2, a, lam, mu2, X, tol=1e-11, stop=True):
    r0 = 1e-4; d2p = a*a/3; d2u = ((1+mu2-w2)*a+lam*a**3)/3
    y0 = [1+d2p*r0**2/2, d2p*r0, a+d2u*r0**2/2, d2u*r0, a*a*r0**3/3, 0]
    ev = lambda r, y, *z: abs(y[2])-1.5*a
    ev.terminal = stop
    return solve_ivp(rhs, (r0, X), y0, 'DOP853', args=(w2, lam, mu2), rtol=tol, atol=1e-13, events=ev)
def state(a, lam=0., mu=0., nodes=0):
    """Fix u(0)=a. Bisect the internal frequency on the number of zeros of u, stop where the tail is smallest."""
    mu2 = mu*mu; X = 60/a*(1+nodes)
    zeros = lambda w2: (np.diff(np.sign(run(w2, a, lam, mu2, X).y[2])) != 0).sum()
    lo, hi = 1+mu2, 1+mu2+4*a*(2+nodes)**2+2*lam*a*a+a*a
    for _ in range(48):
        mid = (lo+hi)/2; lo, hi = (lo, mid) if zeros(mid) > nodes else (mid, hi)
    s = run(lo, a, lam, mu2, X); r, y = s.t, s.y
    size = np.abs(y[2])+np.abs(y[3]); z = np.where(np.diff(np.sign(y[2])) != 0)[0]
    k = z[nodes-1]+1 if nodes else 0
    k += np.argmax(np.abs(y[2][k:-1])*(np.arange(k, len(r)-1) < .8*len(r))); i = k+np.argmin(size[k:])
    p, dp, u, du, n, e = y[:, i]; R = r[i]; q = R*R*dp; f = p+q/R; w = np.sqrt(lo)
    return dict(w=w/f, M=4*np.pi*(e+q*q/(2*R))/f, N=4*np.pi*w*n, q=q, own=4*np.pi*mu2*n/f, mu=mu/f,
                dens=y[2], rad=r*f, a=a, tail=size[i]/a)
def at_mass(M, lam=0., mu=0., nodes=0):
    """Tune u(0), and mu in units of f, to reach total energy M."""
    def st(la):
        a = np.exp(la)
        m = 0. if mu == 0 else brentq(lambda x: state(a, lam, x, nodes)['mu']-mu, mu, 6*mu, xtol=1e-7)
        return state(a, lam, m, nodes)
    return st(brentq(lambda la: st(la)['M']-M, np.log(.03), np.log(2.), xtol=1e-8))
if __name__ == '__main__':
    M = 13.0; ref = None
    print('all with total energy M = 13 f, one conserved number N, h=1')
    print('%-34s %9s %9s %11s %13s %11s %12s'%('source','w/f','N','4 pi q','4 pi q f/M-1','own scale','virial check'))
    for name, k in (('ground cloud', {}), ('repulsion lam=1', dict(lam=1.)), ('repulsion lam=5', dict(lam=5.)),
                    ('excited cloud, one node', dict(nodes=1)), ('control: own mass 0.5 f', dict(mu=.5))):
        s = at_mass(M, **k); Q = 4*np.pi*s['q']
        print('%-34s %9.5f %9.5f %11.7f %13.2e %11.6f %12.1e'%(name, s['w'], s['N'], Q, Q/s['M']-1, s['own']/s['M'], (Q+s['own'])/s['M']-1))
