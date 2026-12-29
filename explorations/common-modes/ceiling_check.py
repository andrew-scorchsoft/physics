"""Replay the finite-ceiling examples in CEILING.md with mpmath.

This is a deterministic algebra check. No experimental data or fitted input.
The projected probe residue is also checked through the full determinant.
"""
from itertools import product
import mpmath as mp


def check(d, scale, z):
    a = mp.mpf('0.8')
    kappa = mp.mpf('0.25')
    n = 2*d+1
    slopes = [1] + [1 + mp.mpf(j)/10 for j in range(1, d)] + [0]*(d+1)
    G = mp.diag([mp.sqrt(abs(t-a)) for t in slopes])
    A = mp.diag(slopes)
    # Build the physical matrix without using the eliminated tridiagonal.
    basis = mp.eye(n)
    K = mp.zeros(n)
    for j in range(d):
        q = (basis[:, j]-basis[:, j+d])/mp.sqrt(2)
        p = ((basis[:, j+1]+basis[:, j+1+d])/mp.sqrt(2)
             if j+1 < d else basis[:, 2*d])
        b = 2 if j == 0 else scale
        c = kappa if j == 0 else kappa*mp.sqrt(scale)
        K += b*q*q.T + c*(q*p.T + p*q.T)
    H = a*mp.eye(n)+G*K*G
    assert abs(H[0, 0]-1) < mp.mpf('1e-100')
    assert mp.eigsy(H, eigvals_only=True)[0] > a/2
    assert mp.eigsy(H+A, eigvals_only=True)[n-1] < 10*scale

    shifted = H + z*A - a*(1+z)*mp.eye(n)
    roots, vectors = mp.eigsy(shifted)
    idx = min(range(n), key=lambda i: abs(roots[i]))
    actual = abs(roots[idx])
    weight = vectors[0, idx]**2
    # In the paired basis the first row can use only column two. This
    # forces column one in the second row, etc, ending in the singleton -z.
    predicted = (-1)**(d+1)*z**n * mp.fprod(abs(t-a) for t in slopes)
    assert abs(mp.fprod(roots)/predicted-1) < mp.mpf('1e-28')
    # The probe cofactor gives the spectral weight at this simple line.
    at_root = shifted-roots[idx]*mp.eye(n)
    residue = mp.det(at_root[1:, 1:])/mp.fprod(
        roots[j]-roots[idx] for j in range(n) if j != idx)
    assert abs(residue-weight) < mp.mpf('1e-45')
    assert weight > mp.mpf('0.79')

    # Physical residual bound via the congruent chain.
    h = -z
    for j in reversed(range(d)):
        b = 2 if j == 0 else scale
        c = kappa if j == 0 else kappa*mp.sqrt(scale)
        h = -z*z/(b-c*c/h)
    bound = z**n/(kappa**(2*d)*scale**(d-1))
    assert actual <= max(abs(t-a) for t in slopes)*abs(h)
    assert abs(h) <= bound
    return weight, actual/bound


if __name__ == '__main__':
    mp.mp.dps = 120
    for d in range(1, 6):
        results = [check(d, r, z) for r, z in product(
            [1, 25, 1000], map(mp.mpf, ['0.001', '0.0001', '0.00001']))]
        weight, ratio = zip(*results)
        print(f'd={d}, {len(results)} cases, lowest weight {float(min(weight)):.8f}, '
              f'error / chain bound {float(min(ratio)):.6f} to {float(max(ratio)):.6f}')
