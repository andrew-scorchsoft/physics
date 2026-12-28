"""Independent seed check for D170. Run with Python 3, NumPy and SciPy."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.special import roots_legendre

K, D, R = 0.001, 0.01, 0.04
FOUR_PI = 4 * np.pi


def moments(order):
    """Integrate in u = u_max sin(theta). Last two returns are E0 int H²(-F_E) dv."""
    nodes, weights = roots_legendre(order)
    theta = np.pi / 4 * (nodes + 1)
    x, y = np.sin(theta), np.cos(theta)
    vol = FOUR_PI * np.pi / 4 * weights * x**2 * y

    def integrate(Y):
        if Y <= 0:
            return np.zeros(4)
        cap = np.expm1(2 * K * Y) / K
        u2 = cap * x**2
        H = np.sqrt(1 + K * u2)
        # Rationalise 1 - H exp(-K Y) near the last occupied velocity.
        red = np.exp(K * Y)
        t = cap * y**2 / (red * (red + H))
        phase = np.expm1(K * t) / K
        damp = np.exp(-D / t)
        psi = phase * damp
        slope = np.exp(K * t) * damp + phase * (damp / t) * (D / t)
        dv = cap**1.5 * vol
        return np.array([dv @ (H * psi), dv @ (u2 * psi / (3 * H)),
                         dv @ (H**2 * slope),
                         red * (dv @ ((H**3 / u2 + 3 * K * H) * psi))])
    return integrate


def check(order, step):
    integrate = moments(order)
    density, pressure, susceptibility, _ = integrate(1.)
    r0 = 1e-6
    init = [1 - FOUR_PI * (density / 3 + K * pressure) * r0**2 / 2,
            FOUR_PI * density * r0**3 / 3, FOUR_PI * susceptibility * r0**3 / 3]

    def rhs(r, state):
        Y, U, _ = state
        rho, p, slope, _ = integrate(Y)
        s2 = 1 - 2 * K * U / r
        area = FOUR_PI * r**2
        return [-(U / r**2 + K * FOUR_PI * r * p) / s2,
                area * rho, area * np.sqrt(s2) * slope]

    def edge(r, state):
        return state[0]

    edge.terminal = True
    sol = solve_ivp(rhs, (r0, 2.), init, method="DOP853", dense_output=True,
                    events=edge, rtol=2e-12, atol=2e-15, max_step=step)
    assert sol.status == 1
    rs = sol.t[-1]
    M = K * sol.y[1, -1]
    E0 = np.sqrt(1 - 2 * M / rs)
    Smax = sol.y[2, -1] / E0
    r = brentq(lambda r: r - R * E0 * np.exp(-K * sol.sol(r)[0]), r0, rs,
               xtol=1e-15)
    q = -K * r * rhs(r, sol.sol(r))[0]
    print(f"order {order}, max step {step:g}: rs={rs:.12g} E0={E0:.12g} M={M:.12g}")
    print(f"R={R}: r={r:.12g} q={q:.12g} m/r={K*sol.sol(r)[1]/r:.12g}")

    def grid(n):
        # Midpoint Nystrom quadrature of K P K*, with prefix/suffix products.
        dr = rs / n
        r = (np.arange(n) + 0.5) * dr
        Y, U, J = sol.sol(r)
        S = J / E0
        s2 = 1 - 2 * K * U / r
        p = np.array([integrate(a)[1] for a in Y])
        q = K * (U / r + FOUR_PI * K * r**2 * p) / s2
        w = E0 * np.exp(-K * Y) * (1 + 2 * q) / (s2**1.5 * r**2)
        # Collapse exterior into one exact degree of freedom.
        a = np.sqrt(np.r_[w * dr, 1 / (rs - 2 * M)])
        S = np.r_[S, Smax]

        def largest(project):
            def apply(v):
                b = a * v
                right = np.cumsum(b[::-1])[::-1] - b
                result = np.cumsum(S * b) + S * right
                if project:
                    result -= S * ((S @ b) / Smax)
                return a * result

            op = LinearOperator((n+1, n+1), matvec=apply, dtype=float)
            return eigsh(op, k=1, which="LA", v0=np.ones(n+1), tol=1e-12,
                         return_eigenvectors=False)[0]
        return largest(True), largest(False)

    estimates = []
    for n in (256, 512, 1024, 2048):
        projected, full = grid(n)
        estimates.append(projected)
        print(f"  {n:4d} projected={projected:.10f} full={full:.10f}")

    # Use the integrated-by-parts susceptibility, without differentiating psi.
    def shoot(omega):
        def ode(r, values):
            Y, U, _ = sol.sol(r)
            _, pressure, _, alt = integrate(Y)
            s2 = 1 - 2 * K * U / r
            q = K * (U / r + FOUR_PI * K * r**2 * pressure) / s2
            w = E0 * np.exp(-K * Y) * (1 + 2 * q) / (s2**1.5 * r**2)
            B = FOUR_PI * r**2 * np.sqrt(s2) * alt / E0
            return B * values[1], -omega * w * values[0]

        z0 = FOUR_PI * integrate(1.)[3] * r0**3 / (3 * E0)
        p0 = 1 - omega * E0 * np.exp(-K) * z0 / (2 * r0)
        out = solve_ivp(ode, (r0, rs), [z0, p0], method="DOP853",
                        rtol=2e-11, atol=2e-14, max_step=step)
        assert out.success
        return out.y[0, -1]

    omega = brentq(shoot, 0.5, 1.5, xtol=1e-12)
    print(f"  shooting={1/omega:.12f} gap={1 - 1/omega:.12f}")
    delta = np.diff(estimates)
    assert np.allclose(delta[:-1] / delta[1:], 4, rtol=0.02)
    assert abs(1/omega - projected) < 1e-6
    assert abs(1/omega - (projected + delta[-1]/3)) < 1e-8
    assert projected < 31/32 and full > 1


if __name__ == "__main__":
    check(64, 0.02)
    check(128, 0.01)
