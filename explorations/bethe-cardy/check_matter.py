"""Numerical check of (1) in cancellation.md, including complex phases.

Run with OPENBLAS_NUM_THREADS=1 python check_matter.py (Python 3, NumPy).
Equation numbers and Table 8 refer to arXiv:2612.35637.

Solve the (B.32) branch in the coroot basis. Independently evaluate its
integrand and Jacobian from the original products, then compare the remainder
to (1) modulo 2 pi i. We divide out the proposed orbit multiplicity on both
sides, so this checks neither the orbit count nor dominance. Finite numerical
checks do not certify the large-rank inverse or uniform error bounds.

The fixed examples obey (B.16). We also check convergence of both series
at the displaced point. Small ranks at other parameters may leave the strip.
"""

import numpy as np


TAU = 2j * np.pi


def wrap(value):
    return value - TAU * np.rint(value.imag / TAU.imag)


def logdet(matrix):
    sign, magnitude = np.linalg.slogdet(matrix)
    assert sign != 0
    return np.log(sign) + magnitude


def model(kind, n, omega, eta):
    """Return positive roots, simple coroots, K diagonal and matter weights."""
    nodes = [('A', n), ('A', 2*n)] if kind == 'Laufer' else [(kind, n)]
    width = sum(size for _, size in nodes)
    eye = np.eye(width)
    positive, basis, diagonal = [], [], []
    offset = 0
    for group, size in nodes:
        e = eye[offset:offset+size]
        offset += size
        i, j = np.triu_indices(size, 1)
        roots = e[i] - e[j]
        coroots = e[:-1] - e[1:]
        if group != 'A':
            roots = np.vstack((roots, e[i] + e[j]))
            if group in ('B', 'C'):
                scale = 1 if group == 'B' else 2
                roots = np.vstack((roots, scale * e))
                coroots = np.vstack((coroots, (2/scale) * e[-1]))
            else:
                coroots = np.vstack((coroots, e[-1] + e[-2]))
        positive.extend(roots)
        basis.extend(coroots)
        p = {'A': size, 'B': 2*size-1, 'C': 2*size+2, 'D': 2*size-2}[group]
        diagonal.extend([p] * size)

    # The adjoint chirals of Laufer live only on the last node, SU(2N).
    adj = np.vstack((roots, -roots, np.zeros((len(coroots), width))))
    d = omega - eta/2
    if kind == 'Laufer':
        bif = (e[:, None] - eye[None, :n]).reshape(-1, width)
        xi = .06 + .011j
        matter = [(adj, d/2), (adj, .75*d), (bif, d/2+xi), (-bif, d/2-xi)]
    elif kind == 'A':
        # One conjugate pair of each square. R=1/2 cancels the gauge-R
        # anomaly since T(sym) + T(antisym) = 2N in (A.6) normalisation.
        exterior = e[i] + e[j]
        symmetric = np.vstack((exterior, 2*e))
        matter = [(weights, d/2) for weights in
                  (exterior, -exterior, symmetric, -symmetric)]
    else:
        matter = [(adj, .61*d+.04+.01j), (adj, .69*d-.03-.015j),
                  (adj, .70*d-.01+.005j)]
    weights = np.vstack([w for w, _ in matter])
    delta = np.concatenate([np.full(len(w), z) for w, z in matter])
    return np.array(positive), np.array(basis), np.array(diagonal), weights, delta


def fourier(p, weights, roots, rank, omega, eta, delta, terms=95):
    """(B.10), its derivative in scaled coordinates, and U,V from (1)."""
    q_dual = np.exp(-TAU/omega)
    frac = delta + int(eta > 0)
    chi = frac - omega - .5
    y = np.exp(-TAU*frac/omega)
    phase = np.exp(TAU*(weights @ p))
    forward, reverse = y/phase, q_dual*phase/y
    adjoint = q_dual * np.exp(TAU*(roots @ p))
    # Check the actual moduli before trusting a finite Fourier sum.
    ratio = max(np.max(np.abs(v)) for v in (forward, reverse, adjoint))
    assert ratio**terms < 1e-17, (ratio, terms)
    remainder = np.zeros_like(delta)
    slope = np.zeros_like(delta)
    u = v = 0j
    for m in range(1, terms+1):
        qm = q_dual**m
        factor = 1/(m*(1-qm))
        a, b = forward**m, reverse**m
        remainder += factor * (a+b)
        slope += factor * TAU*m * (b-a)
        # Coefficients in footnote 37.
        c = -1/(TAU*m) - qm/(omega*(1-qm))
        u += factor * (((c-(chi+.5)/omega)*a).sum()
                       - ((c+(chi-.5)/omega)*b).sum())
        v -= 2*factor * ((adjoint**m).sum() + rank*qm)
    return weights.T @ remainder, (weights.T * slope) @ weights, u, v


def direct(p, roots, basis, weights, delta, omega, eta, terms=60):
    """Original nome only. Evaluate (A.4), (A.12b), (B.1) and (D.2)."""
    rank = len(basis)
    q = np.exp(TAU*omega)
    x = delta + omega*(weights @ p)
    z = np.exp(TAU*x)
    zr = np.exp(TAU*omega*(roots @ p))
    # These bounds apply to the omitted tails, not to the first factors.
    max_scale = max(np.max(np.abs(v)) for v in (z, 1/z, zr, 1/zr))
    assert abs(q)**terms * max_scale < 1e-20
    matter = vector = cartan = 0j
    log_theta = np.zeros_like(x)
    slope = np.zeros_like(x)
    for k in range(terms):
        # At equal nomes the k-th gamma factor occurs k+1 times.
        matter += (k+1) * (np.log1p(-q**(k+2)/z) - np.log1p(-q**k*z)).sum()
        vector += (np.log1p(-q**k*zr) + np.log1p(-q**(k+1)/zr)).sum()
        cartan += 2*rank * np.log1p(-q**(k+1))
        a, b = q**k*z, q**(k+1)/z
        log_theta += np.log1p(-a) + np.log1p(-b)
        slope += -a/(1-a) + b/(1-b)
    d = omega - eta/2
    log_p = TAU/2*(x - x*x/d) - log_theta
    twice_rho = roots[:len(roots)//2].sum(axis=0)
    log_q = basis @ (TAU/2*twice_rho + weights.T @ log_p)
    derivative = .5 - x/d - slope
    h = basis @ ((weights.T * derivative) @ weights) @ basis.T
    return matter + vector + cartan - logdet(h), np.max(abs(wrap(log_q)))


def check(kind, n, eta, eps):
    omega = eps*(.45*eta + 1j*np.sqrt(1-.45**2))
    pos, basis, diagonal, weights, delta = model(kind, n, omega, eta)
    a = delta.real - delta.imag*omega.real/omega.imag
    assert np.all((0 < -eta*a) & (-eta*a < 1))
    roots = np.vstack((pos, -pos))
    rank = len(basis)
    gram = (basis * diagonal) @ basis.T
    t = pos.sum(axis=0)/(2*diagonal)
    shift = np.zeros(rank, dtype=complex)
    for _ in range(12):
        p = t + basis.T @ shift
        r, dr, u, v = fourier(p, weights, roots, rank, omega, eta, delta)
        error = TAU*eta*(gram @ shift) + basis @ r
        jac = TAU*eta*gram + basis @ dr @ basis.T
        if np.max(abs(error)) < 1e-12:
            break
        shift -= np.linalg.solve(jac, error)
    else:
        raise ArithmeticError(f'Newton failed for {kind}, {n}, {eta}, {eps}')

    sine = 2*np.log(np.sin(np.pi*(pos @ p))/np.sin(np.pi*(pos @ t))).sum()
    normalised = np.linalg.solve(TAU*eta*gram, jac)
    formula = TAU/2*eta*(shift @ gram @ shift) + u + v + sine - logdet(normalised)

    value, residual = direct(p, roots, basis, weights, delta, omega, eta)
    d = omega - eta/2
    x = delta - d
    dimension = len(roots) + rank
    polynomial = -TAU/(6*omega**2) * (
        (x**3-(1+2*omega**2)*x/4).sum()
        + dimension*(d**3-(1+2*omega**2)*d/4))
    difference = abs(wrap(value - polynomial - formula))
    assert residual < 1e-9 and difference < 1e-9, (kind, n, eta, eps, residual, difference)
    return residual, difference


if __name__ == '__main__':
    print('Model       cases   max Bethe error   max error in (1)')
    for name in ('A', 'B', 'C', 'D', 'Laufer'):
        errors = [check(name, n, eta, eps) for n in (11, 13)
                  for eta in (-1, 1) for eps in (.51, 1.13, 1.82)]
        bethe, formula = np.max(errors, axis=0)
        print(f'{name:<10} {len(errors):>5} {bethe:17.2e} {formula:18.2e}')
