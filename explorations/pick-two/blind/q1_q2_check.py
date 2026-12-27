"""Q1/Q2: Monte Carlo of the average overlap and affinity, against the proved bounds.
nu has density f against the invariant measure of its orbit (null cone or a mass shell).
For p ~ nu:  overlap = E min(1, f(b^-1 p)/f(p)),  affinity = E sqrt(f(b^-1 p)/f(p)).
"""
import numpy as np
from scipy.special import ellipk
from scipy.integrate import quad
rng = np.random.default_rng(1)
N = 2_000_000

def tv_bound(d, h):
    t = np.tanh(h/2)
    return {1: 0.0, 2: 2/np.pi*np.arcsin(t), 3: t}[d]
def phi0(d, h):
    if d == 1: return 1.0
    if d == 2: return 2/np.pi*ellipk(np.tanh(h/2)**2)/np.cosh(h/2)
    return h/np.sinh(h)
def sphere(d, n):
    if d == 1: return rng.choice([-1., 1.], size=(n, 1))
    x = rng.normal(size=(n, d)); return x/np.linalg.norm(x, axis=1, keepdims=True)
def boost(p, u, h):
    E, k = p[:, :1], p[:, 1:]; a = (k*u).sum(1, keepdims=True)
    return np.hstack([np.cosh(h)*E+np.sinh(h)*a, k+u*((np.cosh(h)-1)*a+np.sinh(h)*E)])
def run(d, h, sample, logf):
    p = sample(N); q = boost(p, sphere(d, N), h)
    r = np.exp(np.clip(logf(q)-logf(p), -700, 50))
    return 1-np.minimum(1, r).mean(), np.sqrt(r).mean()

# null cone: invariant measure E^(d-2) dE dOmega.
def null_iso(d, sampleE, lf):
    def s(n):
        E = sampleE(n)[:, None]; return np.hstack([E, E*sphere(d, n)])
    return s, lambda p: lf(p[:, 0])
with np.errstate(divide='ignore', invalid='ignore'):
  for d in (1, 2, 3):
    for h in (0.3, 1.0, 2.0):
        T, B = tv_bound(d, h), phi0(d, h); rows = []
        if d > 1:
            # quadrature of the phi0 formula
            c = quad(lambda t: np.sin(t)**(d-2), 0, np.pi)[0]
            qd = quad(lambda t: np.sin(t)**(d-2)*(np.cosh(h)-np.sinh(h)*np.cos(t))**(-(d-1)/2), 0, np.pi)[0]/c
            assert abs(qd-B) < 1e-8
            rows.append(('null, f=1{E<1}', *run(d, h, *null_iso(d, lambda n: rng.random(n)**(1/(d-1)), lambda E: np.where(E < 1, 0., -1e9)))))
            rows.append(('null, f=exp(-E)', *run(d, h, *null_iso(d, lambda n: rng.gamma(d-1, size=n), lambda E: -E))))
            rows.append(('null, f=E^2 exp(-E) (rises then falls)', *run(d, h, *null_iso(d, lambda n: rng.gamma(d+1, size=n), lambda E: 2*np.log(E)-E))))
            # anisotropic: f = 1{E < 1+0.6 cos theta}
            def s(n):
                u = sphere(d, 8*n); keep = rng.random(8*n) < ((1+.6*u[:, 0])/1.6)**(d-1)
                u = u[keep][:n]; E = (1+.6*u[:, :1])*rng.random((len(u), 1))**(1/(d-1)); return np.hstack([E, E*u])
            rows.append(('null, anisotropic step', *run(d, h, s, lambda p: np.where(p[:, 0] < 1+.6*p[:, 1]/p[:, 0], 0., -1e9))))
            # truncated scale-free (Q2 near-optimiser): f = E^-(d-1) on [1,e^L]
            for L in (20, 200):
                rows.append((f'null, E^-(d-1), log-width {L}', *run(d, h, *null_iso(d, lambda n: np.exp(L*rng.random(n)),
                    lambda E: np.where((E >= 1) & (E <= np.exp(L)), -(d-1)*np.log(E), -1e9)))))
        # hyperbolic ball of radius R on the unit mass shell
        for R in (0.5*h*0.9, 2., 6., 15. if d < 3 else 12.):
            g = np.linspace(0, R, 200001); cdf = np.cumsum(np.sinh(g)**(d-1)); cdf /= cdf[-1]
            def s(n):
                r = np.interp(rng.random(n), cdf, g)[:, None]; return np.hstack([np.cosh(r), np.sinh(r)*sphere(d, n)])
            rows.append((f'mass shell, ball R={R:.3g}', *run(d, h, s, lambda p: np.where(p[:, 0] <= np.cosh(R), 0., -1e9))))
        if d == 1: rows.append(('exact for interval R=15: h/(2R)', h/30, 1-h/30))
        print(f'\n{d}+1, h={h}:  D lower bound {T:.5f}   affinity upper bound {B:.5f}')
        for n, a, b in rows:
            print(f'   {n:42s} D={a:.5f}  aff={b:.5f}', '' if a > T-2e-3 and b < B+2e-3 else '  VIOLATION')
