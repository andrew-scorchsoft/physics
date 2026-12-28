"""Synthetic D164 lens test. Run with Python, NumPy and SciPy. See NUMERICS.md."""
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import expit, roots_legendre

B, C, M, LAM, EPS = 1., 2.1, 0.08, 5e-4, 1e-6  # a = 1
BANDS = [(1.1, 1.5), (1.6, 2.)]  # in impact parameter b


def bump(t, lo, hi, derivative=False):
    """One C-infinity bump of g(t) or its derivative in squared impact t."""
    z = (2*t - lo**2 - hi**2) / (hi**2 - lo**2)
    d = np.maximum(1 - z*z, 1e-6)  # exponential already underflows here
    value = np.exp(1 - 1/d)
    return -4*z*value / ((hi**2-lo**2)*d**2) if derivative else value


def interior(R, band):
    """Independent adaptive integral in b for delta A / EPS below B."""
    def integrand(b):
        return b*bump(b*b, *band) / (b*b - R*R)**1.5
    return -R*R/np.pi * quad(integrand, *band, epsabs=1e-13, epsrel=1e-13)[0]


def inverse(x, coeff, rule):
    """Return delta f / EPS. Substitute t = x + u^2 separately on each band."""
    nodes, weights = rule
    x = np.asarray(x)[..., None]
    total = 0.
    for c, (lo, hi) in zip(coeff, BANDS):
        a = np.sqrt(np.maximum(lo*lo - x, 0))
        b = np.sqrt(np.maximum(hi*hi - x, 0))
        u = (a + b + (b-a)*nodes)/2
        total -= c*(b-a) * np.sum(weights*bump(x + u*u, lo, hi, True), axis=-1,
                                   keepdims=True) / np.pi
    return total[..., 0]


def forward(b, coeff, rule, cut=0.):
    """Integrate 2 delta A dtheta / EPS with R = b / cos(theta)."""
    nodes, weights = rule
    radii = [max(b, cut)] + [r for band in BANDS for r in band if r > max(b, cut)]
    angles = np.arccos(b/np.array(radii))
    result = 0.
    for a, d in zip(angles, angles[1:]):
        theta = (a + d + (d-a)*nodes)/2
        x = (b/np.cos(theta))**2
        result += (d-a)*np.dot(weights, x*inverse(x, coeff, rule))
    return result


def q_scaled(r):
    """Background q / r^2 with S = lambda chi D_0."""
    u = (r-C)/C
    chi = 1. if u <= 0 else 0. if u >= 1 else expit(1/u - 1/(1-u))
    y = M*r*r/(1+r*r)**1.5
    return M*(1+r*r + 3*LAM*chi)/((1+r*r)**2.5 * (1-2*y))


def stress(n, coeff, rule, eps=EPS):
    r = np.linspace(0., 2*C, n+1)
    # Fix the common lapse at the outer boundary by integrating to infinity.
    def rhs(t, phi):
        return [t*q_scaled(t)]
    end = -quad(lambda t: t*q_scaled(t), 2*C, np.inf, epsabs=1e-14)[0]
    sol = solve_ivp(rhs, (2*C, 0.), [end], t_eval=r[::-1], method="DOP853",
                    rtol=1e-12, atol=1e-14)
    assert sol.success
    scale = np.exp(-sol.y[0, ::-1])
    R = r*scale
    Q = np.array([q_scaled(t) for t in r])
    q = r*r*Q
    y0 = M/(1+r*r)**1.5  # y0 and y below are scaled by 1/r^2
    s2 = 1 - 2*r*r*y0
    # Z = (delta A / A0) / r^2 avoids cancellations at and near r = 0.
    Z = eps*scale**2 * inverse(R*R, coeff, rule) * (1-q)*np.sqrt(s2)
    z = Z*r*r
    y = y0 + s2*Z*(1 + z/2)/(1 + z)**2
    assert np.all((q < 1) & (y >= 0) & (2*r*r*y < 1) & (1+z > 0))
    # D, S, P scaled by 1/r^2, with their regular limits at zero.
    D = 3*y + r*np.gradient(y, r, edge_order=2)
    S = Q - (1+2*q)*y
    P = S + (r*np.gradient(S, r, edge_order=2) + q*(D+S))/2
    assert np.all(S[R > C] >= -1e-14)  # unchanged taper, analytic S >= 0
    if len(coeff) == 1:
        assert np.all(y[R < B] < y0[R < B])
    assert np.all(y[R >= C] == y0[R >= C])
    margin = D - np.maximum(abs(S), abs(P))
    assert np.all(margin > 0) and abs(D[1]-D[0]) < 1e-5
    return D[0], margin.min(), (S/D)[R <= C].min(), (P/D).min(), (P/D).max()


def main():
    anchor = .5
    ratio = interior(anchor, BANDS[0])/interior(anchor, BANDS[1])
    print(f"anchor R={anchor}, second coefficient {-ratio:.12g}")
    for coeff in ([1.], [1., -ratio]):
        print("coefficients", coeff)
        for order in (32, 64, 128):
            rule = roots_legendre(order)
            inside = [.1, .5, .8, .99, B]
            outside = [1.05, 1.1, 1.21, 1.32, 1.45, 1.55, 1.7, 1.83, 1.96, 2., C]
            residual = max(abs(forward(b, coeff, rule)) for b in inside)
            error = max(abs(forward(b, coeff, rule) -
                            b*sum(c*bump(b*b, *band) for c, band in zip(coeff, BANDS)))
                        for b in outside)
            print(f"{order:3d}  inside {residual:.3e}  outside {error:.3e}")
        assert max(residual, error) < 1e-9
        R = np.array([.25, anchor, .8])
        A = R**2 * inverse(R**2, coeff, rule)
        check = [sum(c*interior(t, band) for c, band in zip(coeff, BANDS)) for t in R]
        assert np.max(abs(A-check)) < 1e-11
        print("delta A / EPS at", R, "=", A)
        if len(coeff) == 1:
            spurious = forward(.8, coeff, rule, cut=B)
            print(f"omit R < B at b=.8: {spurious:.8f}")
            assert spurious > 1e-3 and np.all(A < 0)
        else:
            assert abs(A[1]) < 1e-11 and A[0]*A[2] < 0
        for n in (2048, 4096, 8192):
            values = stress(n, coeff, rule)
            assert min(values) > 0
            print(f"{n:4d}  centre {values[0]:.10g}  min margin {values[1]:.9g}"
                  f"  min core pr/rho {values[2]:.8g}  pt/rho [{values[3]:.8g}, {values[4]:.8g}]")
        if len(coeff) == 2:
            large = stress(8192, coeff, rule, 10*EPS)
            print(f"10x amplitude: minimum pt/rho {large[3]:.8g}")
            assert large[3] < 0


if __name__ == "__main__":
    main()
