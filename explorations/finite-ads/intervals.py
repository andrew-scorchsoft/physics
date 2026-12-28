"""Finite-patch checks for INTERVALS.md and BLIND-CFT.md.

Compare both inverses to the stress calculated directly from a line map.
A sign error, a non-decreasing mesh error or failure of a doubled chord to
separate the constructed pair would invalidate these tests. Synthetic only.
Run with Python 3, NumPy, SciPy and SymPy.
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline


def inverse_functions():
    """Differentiate both printed formulae under common translation."""
    t, sign = sp.symbols('t sign')
    x, y, z = logs = [sp.Function(name)(t) for name in ('x', 'y', 'z')]
    A, B, C = map(sp.exp, logs)
    a, b = -C/A, B/A
    p = (x.diff(t) - (1-a*a-b*b-A*(a*b.diff(t)-b*a.diff(t)))/(A*a*b))/2
    left = p.diff(t) + p*p - A**-2
    # sign is the orientation of the product of the three signed chords.
    r = ((x+y-z).diff(t) + sign*(A*A-B*B)/(A*B*C))/2
    vertex = r.diff(t) + r*r + C*C/(4*A*A*B*B) - (A**-2+B**-2)/2
    args = [g.diff(t, j) for g in logs for j in range(3)]
    return (sp.lambdify(args, left, 'numpy', cse=True),
            sp.lambdify([sign]+args, vertex, 'numpy', cse=True))


def smooth_test(left, vertex):
    x = np.linspace(0, 1, 51)
    for k in (0., .4):
        # On this patch Q=k^2, D(x,x+r)=sinh(kr)/k.
        def log_d(r):
            return [np.log(np.sinh(k*r)/k if k else r), 0., 0.]
        args = log_d(1)+log_d(2)+log_d(1)
        assert abs(left(*args)-k*k) < 1e-13
        assert abs(vertex(1, *args)-k*k) < 1e-13

    # Only the patch matters. A smooth taper can be placed outside it.
    def profile(u):
        return (u+.02*np.sin(2*u), 1+.04*np.cos(2*u),
                -.08*np.sin(2*u), -.16*np.cos(2*u))

    def stress(u):
        _, v, a, j = profile(u)
        return -.5*j/v + .75*(a/v)**2

    def chord(u, v):
        f, g, a, b = profile(u)
        F, G, A, B = profile(v)
        slope = (G-g)/(F-f)
        return np.array([np.log(np.abs(F-f)/np.sqrt(g*G)),
                         slope-.5*(a/g+A/G),
                         (A-a)/(F-f)-slope**2-.5*(b/g-(a/g)**2+B/G-(A/G)**2)])

    def check(u, jets):
        A, B, C = jets
        predictions = [left(*A, *B, *C), vertex(1, *A, *B, *C),
                       vertex(-1, *A, *C, *B), vertex(1, *B, *C, *A)]
        return max(np.max(np.abs(q-stress(u+j))) for j, q in zip((0, 0, 1, 2), predictions))

    pairs = [(0, 1), (0, 2), (1, 2)]
    A, B, C = [chord(x+i, x+j) for i, j in pairs]
    exact_error = check(x, [A, B, C])
    wrong = np.max(np.abs(vertex(1, *A, *C, *B)-stress(x+1)))
    print(f'Analytic jets, max error {exact_error:.3g}. Wrong middle sign {wrong:.3g}.')
    assert exact_error < 1e-12 and wrong > 1e-3

    errors = []
    for n in [32, 64, 128, 256, 512]:
        h = 1/n
        u = np.linspace(0, 1, n+1)
        # Quadratic on three nodes, one-sided at either end. Only values used.
        noise = .1*h**3*(-1.)**np.arange(n+1)
        jets = []
        for (i, j), weight in zip(pairs, (.25, 1., -.5)):
            vals = chord(u+i, u+j)[0] + weight*noise
            jets.append([vals, np.gradient(vals, h, edge_order=2),
                         np.pad(np.diff(vals, n=2)/h**2, 1, mode='edge')])
        errors.append(check(u, jets))
        print(f'{3*(n+1):4d} readings, log error <= {.1*h**3:.3g}, stress error {errors[-1]:.6g}')
    assert np.all((np.diff(np.log2(errors)) < -.8) & (np.diff(np.log2(errors)) > -1.2))


def collision(n, reciprocal=False, amplitude=.001):
    """Solve two unit steps. Derive readout slopes from interpolated values,
    not by substituting the equation we want to check into each chord.
    """
    t = np.linspace(0., 1., n+1)
    s = (t-.1)/.8
    mask = (s > 0) & (s < 1)
    F = t.copy()
    F[mask] += amplitude*np.exp(4-1/(s[mask]*(1-s[mask])))
    tiles = [CubicSpline(t, F)]
    for _ in range(2):
        prev = tiles[-1]
        if reciprocal:
            # v=1/(b-a), v'=a'v^2-1/a', instead of b'=(b-a)^2/a'.
            sol = solve_ivp(lambda x, v: prev(x, 1)*v*v-1/prev(x, 1), (0, 1),
                            [1/(prev(1)-prev(0))], method='RK45', t_eval=t,
                            rtol=2e-12, atol=2e-14, max_step=1/n)
            B = prev(t)+1/sol.y[0]
        else:
            sol = solve_ivp(lambda x, b: (b-prev(x))**2/prev(x, 1), (0, 1),
                            [prev(1)], method='DOP853', t_eval=t,
                            rtol=2e-12, atol=2e-14, max_step=1/n)
            B = sol.y[0]
        assert sol.success
        tiles.append(CubicSpline(t, B))
    u = np.linspace(0., 1., 4001)
    assert min(np.min(f(u, 1)) for f in tiles) > .5

    def entropy(i, j, u):
        a, b = tiles[i], tiles[j]
        return np.log((b(u)-a(u))/((j-i)*np.sqrt(a(u, 1)*b(u, 1))))

    unit = max(np.max(np.abs(entropy(i, i+1, u))) for i in (0, 1))
    return unit, entropy(0, 2, .5)


def collision_test():
    assert max(abs(v) for v in collision(128, amplitude=0)) < 1e-9
    x = sp.Symbol('x')
    z = (10*x-1)/8
    seed = x + sp.exp(4-1/(z*(1-z)))/1000
    q = -seed.diff(x, 3)/(2*seed.diff(x)) + 3*(seed.diff(x, 2)/seed.diff(x))**2/4
    q0 = float(q.subs(x, sp.Rational(2, 5)))
    print(f'Non-vacuum seed stress Q(0.4) {q0:.10g}.')
    assert .20 < q0 < .21
    residuals = []
    for n in (128, 256, 512):
        unit, double = collision(n)
        u2, d2 = collision(n, reciprocal=True)
        residuals.append(max(unit, u2))
        print(f'{n} cells, max unit residual {max(unit,u2):.3g}, '
              f's(0.5,2.5) {double:.10g}, method gap {abs(double-d2):.3g}')
    assert residuals[-1] < residuals[0]/10
    assert max(unit, u2) < 1e-6 and abs(double) > 1e-4 and abs(double-d2) < 1e-8
    half = collision(512, amplitude=.0005)[1]
    print(f'Half the seed amplitude gives s(0.5,2.5) {half:.10g}.')
    assert .4 < half/double < .6


if __name__ == '__main__':
    smooth_test(*inverse_functions())
    collision_test()
