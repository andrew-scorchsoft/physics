"""Recompute |R| in Eghrari, Fazzi and Krawczyk (2612.35637), Fig. 4(b).

Run OPENBLAS_NUM_THREADS=1 python check_figure.py with Python 3 and NumPy.
Use (3.15), eta=+1 and epsilon=1. No points are digitised. The direct
calculation uses the original nome throughout. The modular calculations
at the end check the branch and give the limiting value independently.
Numbers are floating-point tests, not rigorous enclosures.
"""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'explorations/bethe-cardy'))
from check_modular import limiting_remainder, modes, remainder


def parameters(eps, real):
    tau = 2j * np.arccos(real(-1))
    omega = real(eps) * (1 + 1j*np.sqrt(real(3))) / 2
    r = np.array([62, 65, 73], dtype=real) / 100
    xi = np.array([21+13j, -17+19j, -4-32j], dtype=np.result_type(tau)) / 1000
    delta = r*(omega-real(.5)) + xi
    assert abs(delta.sum() - (2*omega-1)) < 1e-14
    return tau, omega, delta


def roots(group, n):
    """All signed roots as a e_i + b e_j. Storage is quadratic in rank."""
    i, j = np.triu_indices(n, 1)
    i, j = np.tile(i, 2), np.tile(j, 2)
    a, b = np.ones_like(i), np.repeat([1, -1], len(i)//2)
    if group != 'D':
        i, j = np.r_[i, np.arange(n)], np.r_[j, np.arange(n)]
        a, b = np.r_[a, np.full(n, 1 if group == 'B' else 2)], np.r_[b, np.zeros(n, int)]
    twice_rho = np.zeros(n, int)
    np.add.at(twice_rho, i, a)
    np.add.at(twice_rho, j, b)
    return np.tile(i, 2), np.tile(j, 2), np.r_[a, -a], np.r_[b, -b], twice_rho


def direct(group, n, data, p, eps, real, extra, evaluate=False):
    """One Newton evaluation from (B.1). At a zero also compute (A.4), (A.12)."""
    tau, omega, delta = parameters(eps, real)
    q = np.exp(tau * omega)
    depth = int(np.ceil(np.log(1e-24) / np.log(abs(q)))) + extra
    i, j, a, b, twice_rho = data
    u = omega * p.astype(np.result_type(tau))
    x = a*u[i] + b*u[j]
    z = np.exp(tau*x)
    log_p, slope = np.zeros_like(x), np.zeros_like(x)
    for d in delta:
        t = x+d
        w = np.exp(tau*t)
        theta = np.ones_like(t)
        slope += .5 - t/(omega-.5)
        for k in range(depth):
            low, high = w*q**k, q**(k+1)/w
            theta *= (1-low)*(1-high)
            slope += low/(1-low) - high/(1-high)
        log_p += tau/2*(t-t*t/(omega-.5)) - np.log(theta)
    f = tau/2 * twice_rho
    hess = np.zeros((n, n), dtype=x.dtype)
    for k, v in ((i, a), (j, b)):
        np.add.at(f, k, v*log_p)
        np.add.at(hess, (k, k), v*v*slope)
    np.add.at(hess, (i, j), a*b*slope)
    np.add.at(hess, (j, i), a*b*slope)
    f -= tau*np.rint(f.imag/tau.imag)
    # Linear algebra in double precision, even for extended-precision products.
    matrix = hess.astype(complex)
    if not evaluate:
        return np.linalg.solve(matrix, (f/(tau*omega)).astype(complex))
    assert max(abs(f)) < 2e-9, max(abs(f))

    # Pair opposite vector roots by (D.2). For the three adjoints include
    # the n zero weights, and the k+1 multiplicity of equal-nome gamma.
    vector = np.ones_like(z)
    for k in range(depth):
        vector *= (1-z*q**k)*(1-q**(k+1)/z)
    value = np.log(vector).sum()
    for d in delta:
        w = np.r_[z, np.ones(n)] * np.exp(tau*d)
        gamma = np.ones_like(w)
        for k in range(depth):
            gamma *= ((1-q**(k+2)/w)/(1-w*q**k))**(k+1)
        value += np.log(gamma).sum()
    value += 2*n*np.log(1-q**np.arange(1, depth+1)).sum()
    sign, ld = np.linalg.slogdet(matrix)
    # The B,D coroot basis has determinant 2, once on each index of H.
    # Orbit size divided by the Weyl order cancels Gamma_Z in R.
    value -= np.log(sign) + ld + (np.log(real(4)) if group in 'BD' else 0)
    value += tau/2*(len(z)+n)*delta.prod()/omega**2
    return value - tau*np.rint(value.imag/tau.imag), max(abs(f))


def solve(group, n):
    data = roots(group, n)
    scale = {'B': 2*n-1, 'C': 2*n+2, 'D': 2*n-2}[group]
    t = data[-1] / (2*scale)
    p = t.astype(complex)
    # Continue B3 from small epsilon. At rank 200 start at the basic grid.
    for eps in np.linspace(.2, 1, 9) if n == 3 else [1.]:
        for _ in range(12):
            step = direct(group, n, data, p, eps, np.float64, 0)
            p -= step
            if max(abs(step)) < 2e-14:
                break
        else:
            raise ArithmeticError((group, n, eps))
    coarse, _ = direct(group, n, data, p, 1, np.float64, 0, True)
    # Refine the zero and extend the products by four terms. Long double
    # offers additional precision on some platforms, including x86 Linux.
    p = p.astype(np.clongdouble) - direct(group, n, data, p, 1, np.longdouble, 4)
    result, err = direct(group, n, data, p, 1, np.longdouble, 4, True)
    assert abs(coarse-result) < 1e-8, (coarse, result)

    # Check the geometric conditions for the orbit multiplicity. Distinct
    # ordered coordinates and the endpoints exclude a Weyl stabiliser on
    # the cover. Endpoint flips (B,D) and signed reversal (C,D) generate
    # the identifications needed for the omega-centre shifts at these ranks.
    assert np.all(np.diff(p.real) < -1e-6) and max(abs(p.imag)) < .1
    if group in 'BD':
        assert abs(p[0]-.5) < 1e-12
    else:
        assert p[0].real < .5
    if group in 'CD':
        assert max(abs(p+p[::-1]-.5)) < 1e-12
    assert abs(p[-1]) < 1e-12 if group == 'D' else p[-1].real > 0

    # Check the unwrapped modular equation (B.32) using trigonometric
    # addition for the e_i +/- e_j pairs. This tests the branch integer.
    m, c, _ = modes(1., 1, 96)
    phase = 2*np.pi*np.outer(p, m)
    cos = np.cos(phase)
    pairs = 2*np.sin(phase)*(cos.sum(axis=0)-cos)
    if group == 'B':
        pairs += np.sin(phase)
    if group == 'C':
        pairs += 2*np.sin(2*phase)
    residual = p-t + pairs @ (c/(np.pi*m*scale))
    assert max(abs(residual)) < 1e-12, max(abs(residual))
    if n == 3:
        # Independent Newton solve on the modular branch from the basic grid.
        assert abs(result-remainder(group, n, 1., 1)[0]) < 1e-12
    print(f'{group}{n:<3}  {result:.12f}  {abs(result):.12f}  {err:.2g}  {max(abs(residual)):.2g}')
    return result


if __name__ == '__main__':
    print('      R (imaginary part modulo 2 pi)   |R|             max |log Q|, |F|')
    small = solve('B', 3)
    large = [solve(group, 200) for group in 'BCD']
    limit = limiting_remainder(1., 1, 160)
    assert abs(limit-limiting_remainder(1., 1, 96)) < 1e-13
    assert max(abs(value-limit) for value in large) < 1e-8
    print(f'Limit {limit:.12f}  {abs(limit):.12f}')
    print(f'Maximum rank-200 distance to limit = {max(abs(v-limit) for v in large):.2g}')
    print(f'Gap in magnitude (B200 minus B3) = {abs(large[0])-abs(small):.11f}')
