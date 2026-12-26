"""Exact massless scalar test on a symmetric gravitational plane wave.

Run python wave.py next to invert.py. All coordinates are in one fixed
length unit. No metric, wave parameters or state labels enter recover().

Harte & Drivas, arXiv:1202.0540, (3.41)-(3.44), (3.90)-(3.93) give
the world function and van Vleck determinant in Brinkmann coordinates.
Hollowood & Shore, arXiv:1111.3174, (2.29) gives the local Wightman
function used here, with spacetime dimension four and scalar mass zero.
Only the spacelike branch before the first conjugate plane is sampled.
"""
import csv
from math import copysign, cos, cosh, exp, fsum, pi, sin, sinh, sqrt
from pathlib import Path

import numpy as np

from invert import VECTORS, recover


STEPS = tuple(.2 / 2**j for j in range(7))
ORIGIN = np.zeros(4)
OFF_AXIS = np.array([0., .25, -.125, 0.])
ROOT2 = sqrt(2.)
ETA = np.diag([-1., 1., 1., 1.])


def principal(x, y, cross):
    if cross:
        return (x+y)/ROOT2, (x-y)/ROOT2
    return x, y


def geometry(a, b, kappa, cross):
    """Return 2 sigma and Delta. H has eigenvalues kappa, -kappa."""
    dt, dx, dy, dz = a-b
    d = (dt-dz)/ROOT2
    if kappa == 0 or d == 0:
        return -dt*dt + dx*dx + dy*dy + dz*dz, 1.
    if abs(d) >= pi:
        raise ValueError("outside the normal branch")
    x, y = principal(a[1], a[2], cross)
    u, v = principal(b[1], b[2], cross)
    if kappa == -1:
        x, y, u, v = y, x, v, u
    # d/B times [A(X²+X'²)-2XX']. Half angles avoid subtracting
    # nearly equal endpoints or evaluating cos(d)-1 by cancellation.
    sh, si = d/sinh(d), d/sin(d)
    hyper = sh*((x-u)**2 + 2*sinh(.5*d)**2*(x*x+u*u))
    circ = si*((y-v)**2 - 2*sin(.5*d)**2*(y*y+v*v))
    return -dt*dt + dz*dz + hyper + circ, sh*si


def oracle(kappa, cross=False, omega=None):
    """A smooth state variation is an equal mixture of opposite shifts.

    phi = cos(omega*(t-z))/(2 pi) solves the massless equation. Mixing
    plus and minus preserves zero mean and adds phi(a) phi(b) to W.
    omega=None selects the unshifted state, omega=0 a constant addition.
    """
    def W(a, b):
        s2, delta = geometry(a, b, kappa, cross)
        if s2 <= 0:
            raise ValueError("the probe must be spacelike")
        value = sqrt(delta)/s2
        if omega is not None:
            value += cos(omega*(a[0]-a[3]))*cos(omega*(b[0]-b[3]))
        return value/(4*pi*pi)
    return W


def target(p, kappa, cross):
    """Analytic covariant tensors, independent of the geodesic calculation."""
    H = kappa*(np.array([[0., 1.], [1., 0.]]) if cross else np.diag([1., -1.]))
    dU = np.array([1., 0., 0., -1.])/ROOT2
    g = ETA + (p[1:3] @ H @ p[1:3])*np.outer(dU, dU)
    blades = np.array([np.outer(dU, e)-np.outer(e, dU) for e in np.eye(4)[1:3]])
    R = -np.einsum('ij,iab,jcd->abcd', H, blades, blades)
    np.testing.assert_allclose(np.einsum('ac,abcd->bd', np.linalg.inv(g), R), 0., atol=1e-15)
    return g, R


def normal_endpoint(q, kappa, cross):
    """Exponential map at the origin, used only in the centred-ray control.

    X''=H X (U')². Integrating constant geodesic norm gives the V correction
    from the difference between X dot X' at the endpoint and |q_perp|².
    """
    t, x, y, z = q
    d = (t-z)/ROOT2
    if d == 0 or kappa == 0:
        return q
    x, y = principal(x, y, cross)
    def axis(s, sign):
        return (s*sinh(d)/d, s*cosh(d)) if sign > 0 else (s*sin(d)/d, s*cos(d))
    X, vx = axis(x, kappa)
    Y, vy = axis(y, -kappa)
    dv = (X*vx+Y*vy-x*x-y*y)/(2*d)
    X, Y = principal(X, Y, cross)
    return np.array([t+dv/ROOT2, X, Y, z+dv/ROOT2])


def centred_controls(h):
    # The given ten labels at p=0 cannot see the sign of cross polarisation.
    # A neighbouring chord centred at (0,h,h,0) can.
    pos, neg = oracle(1, True), oracle(-1, True)
    for v in VECTORS:
        q = .5*h*v
        assert pos(-q, q) == neg(-q, q)
    q = .5*h*np.array([0., 0., 0., 1.])
    p = np.array([0., h, h, 0.])
    assert pos(p-q, p+q) < neg(p-q, p+q)

    # In exponential labels even general centred rays lose the polarisation.
    # Both transverse components and dU are nonzero in the additional rays.
    rays = np.vstack([VECTORS, [.25, .75, -.5, .5], [-.5, .25, 1., .75]])
    for v in rays:
        q = .5*h*v
        d = h*(v[0]-v[3])/ROOT2
        delta = 1. if d == 0 else d*d/(sin(d)*sinh(d))
        for cross in (False, True):
            for kappa in (-1, 1):
                a, b = (normal_endpoint(s*q, kappa, cross) for s in (-1, 1))
                s2, det = geometry(a, b, kappa, cross)
                np.testing.assert_allclose([s2/h**2, det], [v @ ETA @ v, delta],
                                           atol=5e-14, rtol=0)


def trial(p, kappa, cross, h, state):
    freq = {'base': None, 'constant': 0., 'fixed': pi/.4, 'varying': pi/(2*h)}[state]
    W = oracle(kappa, cross, freq)
    g, R = recover(W, p, h)
    gt, Rt = target(p, kappa, cross)
    ricci = np.einsum('ac,abcd->bd', np.linalg.inv(g), R)
    if kappa == 0 and freq is not None:
        # At the origin the first differences vanish. Only -g_xx,tt/2
        # contributes to R_txtx and g_xx(t) = 1/(1+h² cos²(omega*t)).
        expected = -sin(freq*h)**2/((1+h*h)*(1+h*h*cos(freq*h)**2))
        assert abs(R[0, 1, 0, 1]-expected) < 2e-9
    return dict(profile='cross' if cross else 'plus' if kappa else 'flat',
                kappa=kappa, point='origin' if np.array_equal(p, ORIGIN) else 'off_axis',
                state=state, h=h, g_max=np.max(abs(g-gt)), R_max=np.max(abs(R-Rt)),
                Ricci_max=np.max(abs(ricci)), R_txtx=R[0, 1, 0, 1],
                R_txty=R[0, 1, 0, 2], R_tyty=R[0, 2, 0, 2])


def radial_control(points, coeff, edges):
    """Alternative interpolation with arbitrarily small total excess energy.

    On endpoint i's own time slice prescribe the smooth radial field
    f(r/eps) with zero time derivative, f(v)=exp(-v²/(1-v²)) on |v|<1
    and zero elsewhere. The odd one-dimensional wave r F gives

      2 r F = (r+s) f((r+s)/eps) + (r-s) f((r-s)/eps)

    at radius r and time difference s. At r=0 take f(v)+v f'(v), v=s/eps.
    For small enough eps, F vanishes at every other point, even on the
    light cone. There the zero argument has a vanishing prefactor.

    With u=1/(1-v²), |f'| <= 2 u² exp(1-u) <= 8/e. One unit solution
    therefore costs 2 pi eps integral_0^1 v² f'(v)² dv <= 128 pi eps/(3e²).
    Each edge solution costs at most four times this bound times |d_ij|,
    by the energy norm triangle inequality, even for different time slices.
    Independent random signs kill cross terms in the mean. This controls
    total field energy above vacuum, not local energy density or detector
    cost. A sharp point field has divergent vacuum variance. For a smooth
    equal-time spatial smearing of width a and fixed shape in the free
    massless vacuum, the created one-particle vector has squared norm
    proportional to integral d^3k |fhat(a k)|²/|k|. Its normalised mean
    energy diverges as 1/a. We prove no interpolation for smeared probes.
    """
    eps, grid = 1e-8, 1280
    labels = np.array(list(points))
    exact = np.rint(grid*labels).astype(np.int64)
    assert np.max(abs(grid*labels-exact)) < 1e-10
    assert len(np.unique(exact, axis=0)) == len(points)
    # In the intended rational coordinates, |s|+r < 2, so every nonzero
    # |r-|s|| is >= 1/(2 grid²). Classify null pairs using integers only.
    gap = 1/(2*grid**2)
    assert eps < gap
    assert np.all(np.sum(exact[:, 1:]**2, axis=1) != exact[:, 0]**2)
    null_count = 0
    for start in range(0, len(points), 64):
        delta = exact[start:start+64, None, :]-exact[None, :, :]
        s = abs(delta[:, :, 0])
        r2 = np.einsum('ijk,ijk->ij', delta[:, :, 1:], delta[:, :, 1:])
        diff = r2-s*s
        null_count += np.count_nonzero((diff == 0) & (s != 0))
        r = np.sqrt(r2)
        outer = r+s
        assert np.max(outer) < 2*grid
        # For r>0 the outer term has no support. Evaluate the inner
        # argument by rationalising it so a null pair gives exactly zero.
        inner = np.divide(diff, outer, out=np.zeros_like(r), where=outer>0)
        assert np.all(abs(inner[diff != 0]) > eps*grid)
        values = (outer == 0).astype(float)
        active = (r2 > 0) & (abs(inner) < eps*grid)
        v = inner[active]/(eps*grid)
        values[active] = inner[active]*np.exp(-v*v/(1-v*v))/(2*r[active])
        expected = np.eye(len(values), len(points), k=start)
        assert np.array_equal(values, expected)
    # The evaluated radial basis is the identity. Hence each endpoint
    # vector of mode amplitudes is its sparse row of coeff.
    err = max(abs(fsum(a*coeff[j].get(k, 0.) for k, a in coeff[i].items())-d)
              for (i, j), d in edges.items())
    assert err < 1e-15
    residual = fsum(abs(d) for d in edges.values())
    bound = 4*128*pi*eps/(3*exp(2))*residual
    assert bound < 4.4e-6
    result = dict(endpoints=len(points), pairs=len(edges), null_pairs=null_count//2,
                  grid_denominator=grid, gap_lower_bound=gap, radius=eps,
                  sum_abs_residual=residual, excess_energy_bound=bound,
                  max_covariance_error=err)
    save('wave_energy.csv', [result])
    print("Radial interpolation", result)


def flat_mimic(samples):
    """One fixed flat-space Hadamard state matching a finite list of chords.

    Each nonzero residual d_ij gets an independent equiprobable sign multiplying
    sqrt(|d_ij|) (F_i + sign(d_ij) F_j). The added covariance is a Gram matrix.
    Its diagonal is free. No assumption of bounded energy across tests is made.

    Each F_i is a smooth bump in a common null coordinate. For finite energy
    multiply BOTH its flat t=0 Cauchy data by a smooth spatial cutoff, one on
    the unit ball and zero outside radius two. Finite propagation speed leaves
    the closed-form solutions unchanged throughout |t| + |x| < 1, the only
    region evaluated below. We assume a fixed background without backreaction.
    """
    flat = oracle(0)
    n = np.sqrt(np.array([1., 2., 10.])/13.)
    def null(p):
        if abs(p[0])+np.linalg.norm(p[1:]) >= 1:
            raise ValueError("outside the Cauchy cutoff's domain of dependence")
        return p[0]-n @ p[1:]
    points, edges = {}, {}
    for a, b, target_W in samples:
        # Both the original and flat oracles require spacelike chords.
        i, j = sorted(points.setdefault(tuple(p), len(points)) for p in (a, b))
        assert i != j
        diff = target_W-flat(a, b)
        assert edges.setdefault((i, j), diff) == diff
    projected = np.array([null(np.array(p)) for p in points])
    order = projected.argsort()
    centres = projected[order]
    width = np.diff(centres).min()/3
    assert 0 < width < min(abs(centres))
    coeff = [{} for _ in points]
    for mode, ((i, j), d) in enumerate(edges.items()):
        if d:
            coeff[i][mode] = sqrt(abs(d))
            coeff[j][mode] = copysign(sqrt(abs(d)), d)
    radial_control(points, coeff, edges)
    def evaluate(p):
        # At most one bump is nonzero. This lookup uses only the continuous
        # null coordinate and the already chosen smooth Cauchy data.
        u = null(p)
        k = centres.searchsorted(u)
        k = min((max(0, k-1), min(k, len(centres)-1)), key=lambda i: abs(u-centres[i]))
        s = (u-centres[k])/width
        if abs(s) >= 1:
            return {}
        bump = exp(-s*s/(1-s*s))
        return {m: val*bump for m, val in coeff[order[k]].items()}
    def W(a, b):
        left, right = evaluate(a), evaluate(b)
        return flat(a, b)+sum(val*right.get(m, 0.) for m, val in left.items())
    return W, dict(endpoints=len(points), pairs=len(edges),
                   modes=sum(v != 0 for v in edges.values()), bump_radius=width)


def mimic_test():
    wave, flat = oracle(1), oracle(0)
    samples = []
    def record(a, b):
        value = wave(a, b)
        samples.append((a, b, value))
        return value
    for h in STEPS:
        recover(record, ORIGIN, h)
    mimic, counts = flat_mimic(samples)
    assert len(samples) == counts['pairs'] == len(STEPS)*330
    print("Flat state", counts)
    rows = []
    for h in (*STEPS, STEPS[-1]/2, STEPS[-1]/4):
        fitted = h in STEPS
        differences = []
        def compare(a, b):
            value = mimic(a, b)
            differences.append([abs(value/W(a, b)-1) for W in (wave, flat)])
            return value
        gm, rm = recover(compare, ORIGIN, h)
        gw, rw = recover(wave, ORIGIN, h)
        err_wave, err_flat = np.max(differences, axis=0)
        assert (err_wave if fitted else err_flat) < 1e-14
        if fitted:
            assert np.max(abs(rm-rw)) < 2e-8
        else:
            assert np.max(abs(rm)) < 2e-8
        rows.append(dict(h=h, matched=int(fitted), **counts, W_rel_wave=err_wave,
                         W_rel_flat=err_flat, g_vs_wave=np.max(abs(gm-gw)),
                         R_vs_wave=np.max(abs(rm-rw)), R_vs_flat=np.max(abs(rm)),
                         R_txtx=rm[0, 1, 0, 1]))
    save('wave_mimic.csv', rows)


def main():
    for h in STEPS:
        centred_controls(h)
    rows = []
    cases = [(ORIGIN, 0, False, s) for s in ('base', 'constant', 'fixed', 'varying')]
    for k in (1, -1):
        cases.extend([(ORIGIN, k, False, 'base'), (ORIGIN, k, True, 'base'),
                      (ORIGIN, k, False, 'constant'), (OFF_AXIS, k, False, 'base')])
    for p, k, cross, state in cases:
        series = [trial(p, k, cross, h, state) for h in STEPS]
        rows.extend(series)
        last = series[-1]
        assert last['g_max'] < 1e-4
        if state == 'varying':
            assert last['R_txtx'] < -.99
        elif k or state == 'fixed':
            assert last['R_max'] < .002 and last['R_max'] < series[0]['R_max']/100
        else:
            assert last['R_max'] < 2e-9
        print(last['profile'], k, last['point'], state, last['g_max'], last['R_max'])
    save('wave.csv', rows)
    mimic_test()


def save(filename, rows):
    with Path(__file__).with_name(filename).open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f'{v:.12g}' if isinstance(v, (float, np.floating)) else v
                             for k, v in row.items()})


if __name__ == '__main__':
    main()
