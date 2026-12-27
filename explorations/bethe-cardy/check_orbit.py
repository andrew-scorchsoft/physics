"""Direct product check of EFK arXiv:2612.35637, (3.12) at (3.15).

Run with Python 3 and NumPy. All logs are natural. The imaginary part of
the reported difference is reduced modulo 2*pi. No modular asymptotics
or large-rank formulas enter the evaluation of the Bethe contribution.
"""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np


TAU = 2j * np.pi


def wrap(logarithm):
    return logarithm - TAU * np.rint(logarithm.imag / (2 * np.pi))


def roots(group, n):
    eye = np.eye(n)
    i, j = np.triu_indices(n, 1)
    pos = np.vstack((eye[i] + eye[j], eye[i] - eye[j]))
    if group != 'D':
        pos = np.vstack((pos, eye if group == 'B' else 2 * eye))
    return np.vstack((pos, -pos))


def parameters(eps, eta):
    omega = eps * (eta + 1j * np.sqrt(3)) / 2
    xi = np.array([.021+.013j, -.017+.019j, -.004-.032j])
    deltas = np.array([.62, .65, .73]) * (omega - eta/2) + xi
    assert abs(deltas.sum() - (2 * omega - eta)) < 1e-14
    return omega, deltas


def log_gamma(z, q, terms):
    # At p=q the double product has multiplicity k+1 at total degree k.
    result = np.zeros_like(z)
    for k in range(terms):
        result += (k + 1) * (np.log1p(-q**(k + 2) / z) - np.log1p(-q**k * z))
    return result


def log_theta(z, q, terms, derivative=False):
    value = np.zeros_like(z)
    slope = np.zeros_like(z)
    for k in range(terms):
        a, b = z * q**k, q**(k + 1) / z
        value += np.log1p(-a) + np.log1p(-b)
        if derivative:
            slope += b / (1 - b) - a / (1 - a)
    return value, slope  # slope = z*d/dz log(theta)


def newton(group, n, eps, eta, alpha, start, terms):
    omega, deltas = parameters(eps, eta)
    q = np.exp(TAU * omega)
    twice_rho = alpha[:len(alpha)//2].sum(axis=0)
    k = {'B': 2*n-1, 'C': 2*(n+1), 'D': 2*n-2}[group]
    basic = omega * twice_rho / (2*k)
    u = basic.copy() if start is None else omega * start

    # Newton in the orthogonal L=Z^n coordinates of EFK section 3.1.2.
    # (B.1) and its derivative, calculated from the original theta product.
    for iteration in range(20):
        x = (alpha @ u)[:, None] + deltas
        log_t, slope = log_theta(np.exp(TAU*x), q, terms, True)
        log_p = TAU/2 * (x - x*x/(omega - eta/2)) - log_t
        dlog_p = .5 - x/(omega - eta/2) - slope
        log_q = wrap(TAU/2 * twice_rho + alpha.T @ log_p.sum(axis=1))
        h = alpha.T @ (dlog_p.sum(axis=1)[:, None] * alpha)
        if np.max(np.abs(log_q)) < 5e-13:
            return u, basic, h, np.max(np.abs(log_q))
        u -= np.linalg.solve(h, log_q/TAU)
    raise ArithmeticError((group, n, eps, eta, np.max(np.abs(log_q))))


def solve(group, n, eps, eta, steps=8, terms=12, check=True):
    """Follow u/omega, since a single Newton run at 1.82 can change branch."""
    assert group in ('B', 'C', 'D') and n >= 4 and n % 2 == 0
    alpha = roots(group, n)
    start = None
    for e in np.linspace(1., eps, steps + 1) if eps != 1 else [1.]:
        omega, deltas = parameters(e, eta)
        u, basic, h, error = newton(group, n, e, eta, alpha, start, terms)
        start = u / omega
    q = np.exp(TAU * omega)

    # In the coroot lattice the orbit size divided by |W| is the centre
    # order. Check the conditions for that statement on these samples.
    # Strictly ordered b in [0,1/2] rules out permutations. A flip at
    # b=1/2 needs an odd shift in B,D. A lone flip at zero is absent in D.
    b = u.imag / omega.imag
    a = (u - b * omega).real
    assert np.all(np.diff(b) < -1e-8) and np.max(abs(a)) < .25
    if group == 'C':
        assert b[0] < .5 and b[-1] > 0
    else:
        assert abs(u[0] - omega/2) < 1e-10
        assert abs(u[-1]) < 1e-10 if group == 'D' else b[-1] > 0
    # Omega-centre shifts are Weyl-equivalent by the endpoint flip
    # (B,D) and signed reversal (C,D). Real shifts are distinct because
    # |a| < 1/4 and in B,D an odd integral shift is not a coroot.
    if group in 'CD':
        assert np.max(abs(u + u[::-1] - omega/2)) < 1e-10

    # A.4 and D.2. The n zero weights of each adjoint matter here.
    def log_z(v, depth=terms):
        arguments = np.exp(TAU * (alpha @ v))
        matter = np.exp(TAU*deltas)
        return (log_gamma(arguments[:, None] * matter, q, depth).sum()
                + n * log_gamma(matter, q, depth).sum()
                + log_theta(arguments, q, depth)[0].sum())

    value = log_z(u)
    if check:
        assert abs(value - log_z(u, terms + 5)) < 1e-9
        # Check A.9 directly, including the extra reduced equation in C,D.
        for v in [np.eye(n)[0], np.eye(n)[-1]] + ([np.full(n, .5)] if group in 'CD' else []):
            assert abs(wrap(log_z(u - omega*v) - value)) < 1e-8
        if n == 4:
            # Differentiate the gamma ratios themselves to check H.
            def direct(v):
                z = log_z(v)
                return wrap(np.array([log_z(v-omega*e) - z for e in np.eye(n)])) / TAU

            for j, axis in enumerate(np.eye(n)):
                dv = 1e-5 * axis
                col = (direct(u+dv) - direct(u-dv)) / 2e-5
                assert np.max(abs(col - h[:, j])) < 2e-6
    # C coroot lattice Z^n. B, D have the even-sum lattice, of index two.
    # The two changes of basis in (A.12b) multiply det H by the index squared.
    basis = np.eye(n)
    if group in 'BD':
        basis[-1, :-1] = -1
        basis[-1, -1] = 2
    sign, ld = np.linalg.slogdet(basis.T @ h @ basis)
    log_h = np.log(sign) + ld
    center = 4 if group == 'D' else 2
    cartan = 2*n * np.log1p(-q**np.arange(1, terms + 1)).sum()
    log_index = cartan + value + np.log(center) - log_h
    dim = len(alpha) + n
    residual = wrap(log_index + TAU/2 * dim * deltas.prod()/omega**2 - np.log(center))
    return residual, np.max(np.abs(u-basic)), error


if __name__ == '__main__':
    print("eps  eta rank  residual (real and imaginary)   max displacement  max abs(log Q)")
    for eps in (1.82, 1.0):
        for eta in (1,-1):
            results = {}
            for group in 'BCD':
                for n in (4, 8, 16, 32):
                    res, disp, error = solve(group, n, eps, eta)
                    if n <= 8:
                        fine = solve(group, n, eps, eta, steps=16, terms=16, check=False)
                        assert abs(res - fine[0]) < 1e-9 and abs(disp - fine[1]) < 1e-10
                    results[group, n] = res
                    print(f"{eps:.2f} {eta:+d} {group}{n:02d}   {res:.11f}   {disp:.7g}    {error:.2g}")
            for n in (4, 8, 16, 32):
                assert abs(results['B', n] - results['C', n]) < 1e-8
            assert abs(results['B', 4] - results['D', 4]) > .1
            assert abs(results['B', 32] - results['D', 32]) < 1e-7
