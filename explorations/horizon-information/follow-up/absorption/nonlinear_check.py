"""A fixed-energy trial of the coupled inverse and its short forward lag.

Run with Python, NumPy and SciPy. This tests one family, not optimality.
The numerical checks bound discrepancies, not continuum errors.
"""
from math import exp, log1p, sqrt
import numpy as np
from scipy.special import expn
from scipy.optimize import brentq


def ramp(z):
    """Smooth switch from zero to one."""
    if z <= 0:
        return 0.
    if z >= 1:
        return 1.
    q = 1/(1-z)-1/z
    b = exp(-abs(q))
    return (1 if q >= 0 else b)/(1+b)


START = .1
LOAD = 1.
GAMMA = 4.


def profile(t):
    z = (t-START)/(1-START)
    if z <= 0:
        return 0., 0.
    g = exp(1-1/z)
    return g, g/(z*z*(1-START))


# Substitution u=1/z gives the two integrals in the limiting quotient.
g2 = (1-START)*exp(2)*expn(2, 2.)
dg2 = 5/(4*(1-START))
normalisation = sqrt(8*LOAD/g2)


def integrate(y, n):
    """Cumulative Simpson, including the midpoint of each pair of panels."""
    left, middle, right = y[:-2:2], y[1::2], y[2::2]
    z = np.empty_like(y)
    z[0] = 0.
    z[2::2] = np.cumsum(left+4*middle+right)/(3*n)
    z[1::2] = z[:-2:2]+(5*left+8*middle-right)/(12*n)
    return z


def trial(n, d, scale):
    assert n % 2 == 0
    # x = 1/r. Resolve the far wave at x=O(1/d) on a logarithmic grid.
    k = log1p(d)
    x = np.expm1(k*np.linspace(0., 1., n+1))/d
    x[-1] = 1.
    jac = k*(x+1/d)
    x2 = x*x
    J = jac*x/2
    H = jac*(1-x)/4
    amp = normalisation*scale/d**1.5

    # Last entries of state are m at r=1 and time integral of f^2/2.
    # The latter is only a diagnostic, never used to form the metric.
    def constraints(state):
        u, m = state[:-2], state[-2]
        sq = u*u
        D = np.exp(-integrate(J*sq, n))
        delta = integrate(H*D*sq, n)
        mu = (m*D[-1]+(delta[-1]-delta))/D
        c = D*(.5-x*(.5+mu))
        theta_int = integrate(jac*c*u, n)
        return D, mu, c, theta_int

    def rhs(v, state, f=None):
        u = state[:-2]
        D, mu, c, part = constraints(state)
        if f is None:
            f = amp*profile(v/d)[1]-part[-1]
        theta = f+part
        speed = c*x2/jac
        du = np.empty_like(u)
        # Centred sixth order plus sixth-difference dissipation in the
        # interior. Drop to fourth and then third order at the edges.
        du[2:-2] = (u[:-4]-u[4:]+8*(u[3:-1]-u[1:-3]))*(n/12)
        du[3:-3] = n/60*(u[6:]-u[:-6]+9*(u[1:-5]-u[5:-1])+45*(u[4:-2]-u[2:-4]))
        du[0] = 0.  # speed[0] is zero
        du[1] = n*(-2*u[0]-3*u[1]+6*u[2]-u[3])/6
        du[-2] = n*(2*u[-1]+3*u[-2]-6*u[-3]+u[-4])/6
        du[-1] = n*(11*u[-1]-18*u[-2]+9*u[-3]-2*u[-4])/6
        z = np.empty_like(state)
        z[:-2] = speed*du+x*(c-x*D*(.5+mu))*u-theta
        z[3:-5] += .01*n*np.abs(speed[3:-3])*np.diff(u, n=6)
        z[-2] = (theta[-1]**2-(c[-1]*u[-1])**2)/(2*D[-1])
        z[-1] = .5*f*f
        return z

    def step(v, h, state, f=(None, None, None)):
        p = rhs(v, state, f[0])
        q = rhs(v+h/2, state+h/2*p, f[1])
        r = rhs(v+h/2, state+h/2*q, f[1])
        s = rhs(v+h, state+h*r, f[2])
        return state+(h/6)*(p+2*q+2*r+s)

    def measure(state):
        D, mu, c, _ = constraints(state)
        # Cubic interpolation of c(x) at the marginal sphere.
        assert c[-1] <= 0 < c[-4]
        coeff = np.polynomial.polynomial.polyfit(x[-4:]-1, c[-4:], 3)
        root = brentq(lambda z: np.polynomial.polynomial.polyval(z, coeff),
                      x[-4]-1, 0., xtol=1e-15)
        return -root/(2*(1+root)), abs(mu[0]-state[-1]), D[-1]

    eps = d**-3
    v0 = d-eps
    count = max(300, int(np.ceil(v0*n/(6*k))))
    h = v0/count
    state = np.zeros(n+3)
    for i in range(count):
        state = step(i*h, h, state)
    # Carry a shadow inverse through the final d^-3 layer. Taper its
    # derivative at infinity and feed this into the forward system.
    shadow = state.copy()
    ticks = 24
    h = eps/ticks
    for i in range(ticks//2):
        fs = []
        for j in range(3):
            t = i+j/2
            if j:
                shadow = step(v0+(t-.5)*h, h/2, shadow)
            part = constraints(shadow)[-1]
            f = amp*profile((v0+t*h)/d)[1]-part[-1]
            fs.append(f*(1-ramp(2*t/ticks)))
        state = step(v0+i*h, h, state, fs)
    state = step(d-eps/2, eps/2, state, (0., 0., 0.))
    mass, residual, lapse = measure(state)
    lag = GAMMA/d
    for i in range(8):
        state = step(d+i*lag/8, lag/8, state, (0., 0., 0.))
    later, err, _ = measure(state)
    return (state[-1], d*d*mass/state[-1], d*d*(later-mass)/state[-1],
            max(residual,err), lapse)


def tune(n, d):
    # Secant iteration on sqrt(I) with the exact zero-amplitude datum.
    # Every pass re-evolves the nonlinear equations.
    old, last, scale = 0., -sqrt(LOAD), 1.
    for i in range(8):
        energy, ratio, cost, err, lapse = trial(n, d, scale)
        residual = sqrt(energy)-sqrt(LOAD)
        if abs(energy-LOAD) < 2e-9:
            return scale, energy, ratio, cost, err, lapse
        change = residual*(scale-old)/(residual-last)
        old, last, scale = scale, residual, scale-change
    raise RuntimeError("Load tuning failed")


if __name__ == '__main__':
    print("Trial limits %.7f + %.7f" % (4*dg2/g2, GAMMA/g2))
    print("   d     n     scale          I(d)        ratio     lag cost    mass error    D(d,1)")
    for d in (64, 128, 256, 512, 1024):
        rows = []
        for n in (96, 192):
            a = tune(n, d)
            rows.append(a)
            print("%4d  %4d  %9.6f  %.10f  %10.6f  %10.6f    %8.2e   %.5f" % (d,n,*a), flush=True)

        coarse, fine = rows
        assert fine[4] < coarse[4] and fine[4] < 2e-6
        assert max(abs(fine[j]-coarse[j]) for j in (2,3)) < .002
    assert abs(fine[2]/(4*dg2/g2)-1) < .03
    assert abs(fine[3]/(GAMMA/g2)-1) < .01
