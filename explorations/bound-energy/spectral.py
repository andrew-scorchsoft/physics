"""D249 retrospective numerical check of the one-field witness (OpenAI Codex).

Question: how much of the energy of a plucked sphere reaches the high band?
A wrong prefactor, radial normalisation or power should spoil the trend.
This checks a finite model. The box loses the accumulating outer levels.
It neither bounds that error nor checks the supremum over multiplets.
Run with Python 3, NumPy and SciPy. No holdout data or fitted parameters.
"""
from math import pi, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh, eigvalsh_tridiagonal, solve_banded

C, s, w, W = 0.003, 0.2, 0.005, 1.
a, v, O2, Ma = 1 - 3*C, 1 - 2*C, (pi*s)**2, 1.5
A = 3/sqrt(4*pi)


def limits():
    def moment(n):
        return A**2*w/(pi*Ma)*quad(lambda k: (k*k+v)**-n, 0., sqrt(2*C))[0]
    return np.array([moment(2), O2**2*moment(4)])


def lattice(m, cells, radius):
    # Dirichlet at both ends. Coordinates are sqrt(h)*sqrt(4*pi)*r*phi(r).
    # Work in squared-frequency units of m^2.
    h = 1/cells
    r = np.arange(1, cells*radius)*h
    V = np.where(r <= 1, 1-C*(3-r*r), 1-2*C/r)
    b = -1/(m*h)**2
    diag = V-2*b
    F = -A*(1-3*s*s)*pi*sqrt(h)*np.sin(pi*r)*(r < 1)
    F[cells-1] += A/sqrt(h)
    return diag, b, F*sqrt(w/Ma)/m**2


def fractions(m, cells, radius, step=0.25, cutoff=30):
    """Integrate the difference of two scalar resolvents on vertical lines.

    For real u away from both endpoints the integral of
    Re[1/(u-a/2-iy)-1/(u-1-iy)] over y > 0 divided by pi is
    1 on (a/2,1) and zero elsewhere. The uncoupled oscillator
    cancels because it lies below the strip. The arc contribution
    vanishes. Inserting z^-2 also works since the pole at zero is outside
    the strip. Field eigenvalues are >= a. Restriction to pure fields
    gives at most one coupled eigenvalue below a, and the trial oscillator
    places it below W^2/m^2. Thus this strip selects the required band.
    """
    diag, off, f = lattice(m, cells, radius)
    o = O2/m**2
    assert o < (W/m)**2 < a/2
    H = np.full((3, len(diag)), off, dtype=complex)

    def field(z):
        H[1] = diag-z
        return solve_banded((1, 1), H, f, check_finite=False)

    # Check that a terminal box mode has not landed on the contour.
    # Without a bare pole the Schur complement is strictly decreasing.
    edges = (1-1e-10, 1+1e-10)
    near = eigvalsh_tridiagonal(diag, np.full(len(diag)-1, off),
                               select='v', select_range=edges)
    assert len(near) == 0
    left, right = [o-x-np.sum(f*field(x).real) for x in edges]
    assert left*right > 0

    g = field(0).real
    stiffness = O2-m*m*np.sum(f*g)
    assert stiffness > 0
    dressing = stiffness**2/(1+np.sum(g*g))
    acc = np.zeros(2)
    for y in np.exp(np.arange(-cutoff, 18, step)):
        for x, sign in ((a/2, 1), (1., -1)):
            z = x+1j*y
            D = np.sum(f*field(z))
            # R_A(z)-R_oscillator(z), avoiding large-m subtraction.
            diff = D/((o-z)*(o-z-D))
            acc += sign*y*np.array([diff.real, (diff/z**2).real])
    return m**3*step/pi*acc*np.array([1., dressing])


def dense(m, cells, radius):
    # Independent check of the strip integral and of the initial velocities.
    d, off, f = lattice(m, cells, radius)
    K = np.diag(np.r_[O2/m**2, d])
    K[0, 1:] = K[1:, 0] = f
    i = np.arange(1, len(d))
    K[i, i+1] = K[i+1, i] = off
    h = np.r_[1., -np.linalg.solve(K[1:, 1:], f)]
    vals, U = eigh(K)
    Q = U[:, (vals >= (W/m)**2) & (vals < 1)]
    return np.array([m**3*np.sum(Q[0]**2), m**7*np.sum((h@Q)**2)/(h@h)])


if __name__ == '__main__':
    ref = limits()
    print('Predicted limits of m^3 p and m^7 p_h', ref)
    args = (48, 96, 4)
    direct = dense(*args)
    contour = fractions(*args, step=.125, cutoff=36)
    print('Dense', direct, 'contour', contour, 'relative difference', contour/direct-1)
    np.testing.assert_allclose(direct, contour, rtol=1e-6, atol=0)
    print('m  cells/m  box  dlogy  m^3 p / limit  m^7 p_h / limit')
    for m in (128, 512, 2048, 8192):
        for n, R, step in [(1, 8, .25), (2, 8, .25), (2, 16, .25), (2, 16, .125)]:
            vals = fractions(m, n*m, R, step, 30 if step == .25 else 36)
            print(m, n, R, step, *['%.9f'%q for q in vals/ref], flush=True)
