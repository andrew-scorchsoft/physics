"""Verify ten local observer projections in a four-dimensional orthonormal frame.

Run with Python 3, NumPy and Matplotlib. Outputs conditioning.csv and
conditioning.pdf alongside this file. Signature (-+++), speed of light one.
Norms act on the ten independent lower components and on the ten raw E_uu
values, before any division by the square of the Lorentz factor.
"""
from pathlib import Path
from itertools import combinations, product
import csv
import math

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt

HERE = Path(__file__).resolve().parent
PAIRS = tuple(combinations(range(3), 2))
ROOT2 = math.sqrt(2)
ETA = np.diag([-1., 1., 1., 1.])
COMPONENTS = ((0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (2, 2), (3, 3),
              (1, 2), (1, 3), (2, 3))
CORNERS = np.array(list(product((-1., 1.), repeat=10)))
SWITCH = math.sqrt(1 - 1 / ROOT2)


def observers(v):
    """Rest, +x,-x,+y,-y,+z,-z and three positive face diagonals."""
    if not 0 < v < 1:
        raise ValueError("A subluminal, nonzero boost is required")
    axes = np.eye(3)
    directions = [sign * e for e in axes for sign in (1, -1)]
    directions.extend((axes[i] + axes[j]) / ROOT2 for i, j in PAIRS)
    boosted = np.column_stack((np.ones(9), v * np.array(directions)))
    u = np.vstack(([1., 0., 0., 0.], boosted / math.sqrt(1 - v*v)))
    np.testing.assert_allclose(np.diag(u @ ETA @ u.T), -1, atol=2e-13, rtol=0)
    return u


def projections(u):
    # Contract the basis tensors explicitly. No off-diagonal doubling in
    # the component vector. Both entries of each symmetric basis are filled.
    basis = np.zeros((10, 4, 4))
    for k, (i, j) in enumerate(COMPONENTS):
        basis[k, i, j] = basis[k, j, i] = 1.
    return np.einsum('ia,kab,ib->ik', u, basis, u)


def recover(y, v):
    w = 1 - v*v
    rest, plus, minus, face = y[0], y[1:7:2], y[2:7:2], y[7:]
    mixed = w * (plus - minus) / (4*v)
    diagonal = (w * (plus + minus)/2 - rest) / v**2
    cross = [w / v**2 * (q - (1 + ROOT2) * (plus[i] + plus[j])/4
                         - (1 - ROOT2) * (minus[i] + minus[j])/4)
             for q, (i, j) in zip(face, PAIRS)]
    return np.r_[rest, mixed, diagonal, cross]


def gains(v):
    """Sharp absolute bounds per unit raw error and relative conditioning."""
    w = 1 - v*v
    mixed = w / (2*v)
    diagonal = (1+w) / v**2
    cross = (1+ROOT2)*w / v**2
    # These last two dominate the unit rest gain and the mixed gain.
    absolute = np.maximum(diagonal, cross)
    forward = (1+ROOT2*v)**2 / w
    return mixed, diagonal, cross, absolute, forward * absolute


def optimum():
    """Minimum relative condition number, strictly above the row switch."""
    lo, hi = SWITCH, 1.
    for _ in range(60):
        v = (lo + hi)/2
        # On this branch the logarithmic derivative has the sign of
        # v^2(1+sqrt(2)v) - (1-v^2)(2-v^2), strictly increasing on (0,1).
        if v*v*(1+ROOT2*v) < (1-v*v)*(2-v*v):
            lo = v
        else:
            hi = v
    return (lo + hi)/2


def tidal_control(u):
    """A nonzero, purely electric algebraic Weyl tensor in the rest frame.

    The observer spatial trace vanishes in all ten frames. Individual
    trace-free tidal components remain visible to directional probes.
    """
    electric = np.diag([1., -1., 0.])
    c = np.zeros((4, 4, 4, 4))
    c[0, 1:, 0, 1:] = c[1:, 0, 1:, 0] = electric
    c[0, 1:, 1:, 0] = c[1:, 0, 0, 1:] = -electric
    base = np.einsum('ik,jl->ijkl', np.eye(3), electric)
    c[1:, 1:, 1:, 1:] = (base + base.transpose(1, 0, 3, 2)
                           - base.swapaxes(0, 1) - base.swapaxes(2, 3))
    np.testing.assert_array_equal(c, -c.swapaxes(0, 1))
    np.testing.assert_array_equal(c, -c.swapaxes(2, 3))
    np.testing.assert_array_equal(c, c.transpose(2, 3, 0, 1))
    np.testing.assert_array_equal(c + c.transpose(0, 2, 3, 1)
                                  + c.transpose(0, 3, 1, 2), 0)
    np.testing.assert_array_equal(np.einsum('ac,abcd->bd', ETA, c), 0)
    tidal = np.einsum('abcd,ib,id->iac', c, u, u)
    np.testing.assert_array_equal(tidal[0, 1:, 1:], electric)
    np.testing.assert_allclose(tidal, tidal.swapaxes(1, 2), atol=1e-12)
    np.testing.assert_allclose(np.einsum('iac,ic->ia', tidal, u), 0, atol=1e-11)
    spatial = ETA[None, :, :] + np.einsum('ia,ic->iac', u, u)
    traces = np.einsum('iac,iac->i', spatial, tidal)
    np.testing.assert_allclose(traces, 0, rtol=0, atol=1e-10)
    return max(abs(traces))


def run(v):
    u = observers(v)
    fwd = projections(u)
    rank = np.linalg.matrix_rank(fwd)
    if rank != 10:
        raise ArithmeticError("Projection matrix has lost rank")
    inv = np.column_stack([recover(e, v) for e in np.eye(10)])
    numerical = np.linalg.inv(fwd)
    np.testing.assert_allclose(inv, numerical, rtol=1e-12, atol=1e-12)
    inverse_error = np.max(abs(inv @ fwd - np.eye(10)))
    if inverse_error > 1e-12:
        raise ArithmeticError("Inverse check failed")
    # A finite rather than infinitesimal test. For a linear inverse each
    # component reaches its absolute maximum at some vertex of the error box.
    m, d, c, gain, kappa = gains(v)
    expected = np.r_[1., [m]*3, [d]*3, [c]*3]
    np.testing.assert_allclose(np.sum(abs(numerical), axis=1), expected,
                               rtol=3e-13, atol=3e-13)
    eps = 0.125
    response = np.linalg.solve(fwd, eps*CORNERS.T).T
    peaks = np.max(abs(response), axis=0) / eps
    np.testing.assert_allclose(peaks, expected, rtol=3e-13, atol=3e-13)
    np.testing.assert_allclose(np.linalg.cond(fwd, np.inf), kappa, rtol=1e-12)
    return [v, int(rank), 1., m, d, c, gain, max(peaks), kappa,
            inverse_error, tidal_control(u)]


def figure(vstar):
    ink, teal, burnt = '#183449', '#007577', '#ae471b'
    mpl.rcParams.update({
        'font.size': 10.5, 'text.color': ink, 'axes.labelcolor': ink,
        'axes.titlelocation': 'left', 'axes.titleweight': 'bold',
        'axes.titlepad': 11, 'axes.spines.right': False,
        'axes.spines.top': False, 'axes.spines.left': False,
        'axes.edgecolor': '#9bacb4', 'xtick.color': '#364f5e',
        'ytick.color': '#364f5e', 'pdf.fonttype': 42,
        'ytick.major.size': 0, 'axes.axisbelow': True})
    fig, (a, b) = plt.subplots(1, 2, figsize=(8, 3.25), layout='constrained')
    speed = np.sort(np.r_[np.linspace(.15, .98, 850), SWITCH, .6, vstar])
    *_, worst, relative = gains(speed)
    for ax, ticks, ylim in [
        (a, [1, 2, 5, 10, 20, 50, 100], (.9, 130)),
        (b, [20, 30, 50, 80, 120, 200], (18, 225))]:
        ax.set(yscale='log', ylim=ylim, xlabel=r'Observer speed  $v/c$',
               xticks=[.2, .4, .6, .8, 1.], xlim=(.13, 1.01))
        ax.set_xticklabels(['0.2', '0.4', '0.6', '0.8', '1.0'])
        ax.set_yticks(ticks, labels=list(map(str, ticks)))
        ax.yaxis.set_minor_locator(mpl.ticker.NullLocator())
        ax.grid(axis='y', color='#dee5e8', lw=.75)
    a.plot(speed, worst, c=teal, lw=2.3)
    b.plot(speed, relative, c=ink, lw=2.3)
    a.set_title('A   Fixed absolute error')
    b.set_title('B   Relative conditioning')
    a.set_ylabel('Worst component error / input error')
    b.set_ylabel('Condition number (maximum norm)')
    for ax, x, y, label, pos in [
        (a, .6, gains(.6)[3], '4.56 at 0.60', (.62, 14.2)),
        (b, vstar, gains(vstar)[4], 'Minimum 23.78\nat 0.667', (.45, 64))]:
        ax.scatter(x, y, s=52, color=burnt, zorder=3, edgecolors='white', lw=.9)
        ax.annotate(label, xy=(x, y), xytext=pos, color=burnt, ha='center',
                    va='center', arrowprops=dict(arrowstyle='-', color=burnt,
                                                 shrinkA=4, shrinkB=5, lw=1.1))
    fig.savefig(HERE/'conditioning.pdf', metadata={
        'Title': 'Sensitivity of the ten-observer reconstruction',
        'Creator': 'Andrew Ward / Gravity companion', 'CreationDate': None})
    plt.close(fig)


if __name__ == '__main__':
    vstar = optimum()
    speeds = [.15, .2, .3, .4, .5, SWITCH, .6, vstar, .7, .8, .9, .95, .98]
    rows = [run(v) for v in speeds]
    with (HERE/'conditioning.csv').open('w', newline='', encoding='utf-8') as fp:
        out = csv.writer(fp, lineterminator='\n')
        out.writerow(['v_over_c', 'rank', 'gain_00', 'gain_0i', 'gain_ii',
                      'gain_ij', 'sharp_max_gain', 'max_gain_1024_corners',
                      'kappa_inf', 'inverse_identity_max_abs', 'weyl_trace_max_abs'])
        for row in rows:
            out.writerow([format(x, '.13g') for x in row])
    figure(vstar)
    print(f'Checked {len(rows)} speeds, 10 basis tensors and 1024 error corners per speed.')
    print('At v/c=0.6:', rows[6])
    print('Minimum condition number:', vstar, gains(vstar)[-1])
