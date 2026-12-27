"""Reproduce the two-amplitude inversion and the indistinguishable examples.

Only Python 3, NumPy and SciPy are needed. Forward data use the true
radius on the input sides. Inversion uses only the supplied coefficients.
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.linalg import expm


def volterra(trace, potential, h):
    """One active past edge, uniform mesh. Successive integrations."""
    size = len(trace)
    step = h/(size-1)
    data = np.broadcast_to(trace[:, None], (size, size))
    psi = data.copy()
    for _ in range(30):
        update = cumulative_trapezoid(potential*psi, dx=step, axis=0, initial=0)
        psi_new = data+cumulative_trapezoid(update, dx=step, axis=1, initial=0)
        if np.max(np.abs(psi_new-psi)) < 1.e-14:
            return psi_new[-1, -1]
        psi = psi_new
    raise AssertionError("Volterra convergence")


def experiment(n, h, z, noise, err):
    # R=exp(z_1*u+z_2*v); s=0. Exact characteristic potentials.
    x = np.linspace(-h, 0, n+1)
    ramp = (x+h)/h
    m = np.outer(z, z)
    def forward(j):
        trace = np.exp(z[j]*x-z[1-j]*h)*ramp
        return volterra(trace, m[0, 1], h)

    readings = np.array([forward(0), forward(1)]) + noise * np.array([1., -1.])
    # This intentionally inconsistent auxiliary observation forces us to
    # specify the order of our paths, first u then v.
    measured = m + err*np.array([[1., 0.75], [0.75, -1.]])
    a, b, c = measured[0, 0], measured[0, 1], measured[1, 1]
    u = np.array([[0, 1, 0], [a, 0, 0], [b, 0, 0]])
    v = np.array([[0, 0, 1], [b, 0, 0], [c, 0, 0]])
    eu, ev = expm(-h*u), expm(-h*v)
    def columns(mat):
        sol = solve_ivp(lambda t, y: (mat@y.reshape(3, 3)).ravel(),
                        (0, -h), np.eye(3).ravel(), t_eval=x[::-1],
                        atol=1.e-14, rtol=1.e-12, method="DOP853")
        assert sol.success
        return sol.y[:, ::-1].T.reshape(-1, 3, 3)
    bottom = (ev @ columns(u))[:, 0, :]
    left = (columns(v) @ eu)[:, 0, :]
    # Linear prediction in the three entries (1, z_u, z_v).
    model = np.array([[volterra(edge[:, k]*ramp, b, h) for k in range(3)]
                      for edge in (bottom, left)])
    estimate = np.linalg.solve(model[:, 1:], readings - model[:, 0])
    return readings, np.max(np.abs(estimate-z)), np.linalg.svd(
        model[:, 1:]/h, compute_uv=False).min()


def independent_forward(z, h, n):
    # Centre each cell of phi_uv+z_u phi_v+z_v phi_u=0.
    # March along diagonals, without the reduced equation or a radius factor.
    du, dv = z*h/(2*n)
    field = np.zeros((n+1, n+1))
    field[:, 0] = np.arange(n+1)/n
    for k in range(2, 2*n+1):
        i = np.arange(max(1, k-n), min(n, k-1)+1)
        j = k-i
        field[i, j] = ((1+du-dv)*field[i, j-1]+(1-du+dv)*field[i-1, j]
                       -(1-du-dv)*field[i-1, j-1])/(1+du+dv)
    return field[n, n]


def hard_pairs():
    # Smooth compact cutoff g(t)=t exp(t/(t+1)) on (-1,0], zero to its left.
    # g''=exp(1-1/x)*(3x-1)/x^4, x=t+1.
    t = np.linspace(-1., 0., 10001)[1:]
    x = t+1
    e = np.exp(1.-1./x)
    g, gp = t*e, e*(1+t/x**2)
    gpp = e*(3*x-1)/x**4
    assert abs(gp[-1]-1) < 1.e-13
    assert max(np.max(abs(a)) for a in (g, gp, gpp)) <= 100
    for alpha in (0., .5, 1.):
        for d in (1.e-4, 1.e-6, 1.e-10):
            eta = .1
            width = (d/eta)**(1/(2+alpha))
            a = 1/1600
            # Receivers see at most this much for *any* derivative-limited
            # trace at any permitted h in the support.
            discrepancy = 2*a*eta*width**2*abs(g)*(-width*t)**alpha
            assert np.max(discrepancy) < 2*d
            for sign in (-1, 1):
                fu = -200*a*eta*width*t+sign*a*eta*width*gp
                fuu = a*eta*(-200+sign*gpp)
                assert np.max(fuu) <= 0 and np.max(abs(fuu)) < eta/2
                assert np.isclose(fu[-1], sign*a*d**(1/(2+alpha))
                                  *eta**((1+alpha)/(2+alpha)), rtol=1.e-11, atol=1.e-18)
    print("Compact lower pairs and derivative budgets passed")


if __name__ == "__main__":
    slopes = np.array([-.30, -.42])
    for n in (32, 64, 128, 256):
        data, error, singular = experiment(n, .3, slopes, 0., 0.)
        direct = np.array([independent_forward(s, .3, n)
                           for s in (slopes, slopes[::-1])])
        diff = np.max(abs(direct-data))
        print("steps, direct field discrepancy, slope error", n, diff, error)
        assert error < 5.e-11 and diff < .002/n**2
    for eta in (0., .1, 1.):
        for delta in (1.e-4, 1.e-6, 1.e-8):
            h = min(.15, (delta/eta)**.5) if eta else .15
            _, error, singular = experiment(64, h, slopes, delta, eta)
            ratio = error/(delta/h+eta*h)
            print("eta, delta, h, normalised slope error", eta, delta, h, ratio)
            assert singular > .8 and ratio < 2
    hard_pairs()
