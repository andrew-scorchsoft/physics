"""Independent checks of the energy budget, mode by mode. No use of rho-dot = Q - 4 H rho.

Tensor modes in an expanding background:  h'' + 2 (a'/a) h' + k^2 h = a^2 xi,
<xi xi> = S delta(eta-eta') a^-4 per mode (the invariant delta function), S = 4 D.
Noise acts on a mode only while k/a < Lambda (cut-off at a fixed physical length).

A. Exact second moments (three coupled ODEs per mode), any background.
B. Monte Carlo of the stochastic equation in the radiation era.
C. Closed form in the radiation era."""
import numpy as np
from scipy.integrate import solve_ivp


def moments_rad(k, Lam, eta1, S=1.0, eta0=1e-4):
    """Radiation era with a = eta. y = <h^2>, <h h'>, <h'^2>. Returns <h'^2>/a^2 + k^2<h^2>/a^2."""
    def f(e, y):
        on = 1.0 if k / e < Lam else 0.0
        H = 1 / e
        return [2 * y[1], y[2] - 2 * H * y[1] - k * k * y[0],
                -4 * H * y[2] - 2 * k * k * y[1] + S * on]      # (a^2)^2 a^-4 = 1
    ts = sorted({eta0, min(max(k / Lam, eta0), eta1), eta1})
    y = [0., 0., 0.]
    for u, v in zip(ts[:-1], ts[1:]):
        # integrate each side of the switch-on separately
        mid = 0.5 * (u + v); on = 1.0 if k / mid < Lam else 0.0
        g = lambda e, y: [2*y[1], y[2] - 2/e*y[1] - k*k*y[0], -4/e*y[2] - 2*k*k*y[1] + S*on]
        y = solve_ivp(g, (u, v), y, method="LSODA", rtol=1e-9, atol=1e-14).y[:, -1]
    return y


def closed_rad(k, Lam, eta1, S=1.0, eta0=1e-4):
    """chi = a h obeys chi'' + k^2 chi = a^3 xi, so <chi'^2 + k^2 chi^2> = S int a^2 deta."""
    s = max(k / Lam, eta0)
    return S * max(eta1**3 - s**3, 0) / 3


def mc_rad(k, eta1, S=1.0, eta0=0.02, n=4000, dt=2e-3, seed=1):
    """Split-step simulation: exact oscillator rotation of chi, then a kick."""
    rng = np.random.default_rng(seed)
    m = int(round((eta1 - eta0) / dt)); e = eta0
    x = np.zeros(n); p = np.zeros(n); c, s = np.cos(k*dt), np.sin(k*dt)
    for _ in range(m):
        p += np.sqrt(S * dt) * (e + 0.5*dt) * rng.standard_normal(n) * 1.0
        x, p = c*x + s*p/k, -k*s*x + c*p
        e += dt
    en = p**2 + (k*x)**2
    return en.mean(), en.std() / np.sqrt(n), S * (eta1**3 - eta0**3) / 3


def energy_sum_rad(Lam, eta1, S=1.0, n=60):
    """int d^3k/(2 pi)^3 of the energy density a^-2 <h'^2 + k^2 h^2>/2 from method A,
    against S Lambda^3/(12 pi^2) t/3, which is what rho-dot = Q - 4 H rho gives."""
    ks = np.linspace(0, Lam * eta1, 2*n + 1)[1::2]; dk = ks[1] - ks[0]
    tot = 0
    for k in ks:
        y = moments_rad(k, Lam, eta1, S)
        tot += dk * k*k / (2*np.pi**2) * 0.5 * (y[2] + k*k*y[0]) / eta1**2
    t = eta1**2 / 2
    return tot, S * Lam**3 / (12*np.pi**2) * t / 3


def moments_lcdm(k_over_H0, Lam_over_H0, om=0.315, orad=9.2e-5):
    """Matter plus Lambda as well: <h'^2 + k^2 h^2> today for one mode by second moments,
    against S int a dt (the per-mode form of the same energy law)."""
    ol = 1 - om - orad
    Hc = lambda a: np.sqrt(om/a + orad/a**2 + ol*a*a)        # conformal Hubble
    a0 = max(1e-5, k_over_H0 / Lam_over_H0)
    def g(N, y):
        a = np.exp(N); h = Hc(a)
        return [2*y[1]/h, (y[2] - 2*h*y[1] - k_over_H0**2*y[0])/h,
                (-4*h*y[2] - 2*k_over_H0**2*y[1] + 1.0)/h]
    y = solve_ivp(g, (np.log(a0), 0), [0, 0, 0], method="LSODA", rtol=1e-8, atol=1e-16).y[:, -1]
    N = np.linspace(np.log(a0), 0, 20001); a = np.exp(N)
    return y[2] + k_over_H0**2*y[0], np.trapezoid(a*a/Hc(a), N)


if __name__ == "__main__":
    for k in (3., 10., 30.):
        y = moments_rad(k, 40., 5.); e = (y[2] + k*k*y[0])
        chi = 25*e        # a^2 (h'^2 + k^2 h^2), equals chi energy up to O(1/(k eta))
        print("k", k, "moments", chi, "closed", closed_rad(k, 40., 5.))
    print("Monte Carlo", mc_rad(10., 5.))
    print("sum over modes", energy_sum_rad(40., 5.))
    for k in (30., 100., 300.): print("LCDM mode", k, moments_lcdm(k, 1e4))
