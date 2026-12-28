"""Independent checks. Run with Python 3, NumPy and SciPy. No project imports."""
from decimal import Decimal as D, localcontext
from fractions import Fraction
from math import factorial
import numpy as np
from scipy.linalg import expm


def walk(n):
    # Powers of the real-space Hamiltonian without the scalar shift. Choose
    # identity at 0 and reverse every other port to minimise the contrast.
    mobile, bound = [1] + [0]*(n-1), [0]*n
    real, imag = [0]*n, [0]*n
    scale = factorial(26)
    for k in range(27):
        factor = (-1)**((k+1)//2) * (scale // factorial(k))
        part = imag if k % 2 else real
        for j in range(n):
            part[j] += factor*bound[j]
        mobile, bound = ([bound[j]+mobile[j-1]+mobile[(j+1)%n]
                          for j in range(n)], mobile)
    raw = [u*u+v*v for u, v in zip(real, imag)]
    return Fraction(2*raw[0]-sum(raw), scale**2)


def controlled(counts):
    # Pure columns, one per starting bath microstate. Evolve probe + retained
    # qubit + bath together while driving both qubits, then filter and reuse.
    levels = np.repeat(np.arange(4), [2, 4, 16, 32])
    size = len(levels)
    pair = np.zeros((size, size))
    for j, count in enumerate(counts):
        for k in range(count):
            pair[np.where(levels == j+1)[0][-1-k], np.where(levels == j)[0][k]] = 1
    q = .5
    p = q**levels
    psi = np.kron(np.array([1, 0, 0, 1j])[:, None]/np.sqrt(2),
                  np.diag(np.sqrt(p/p.sum())))
    bare = np.diag(np.repeat([0, 0, 1, 1], size) + np.tile(levels, 4))
    rising = np.kron([[0, 1], [0, 0]], np.eye(2))
    v = np.kron(rising, pair)
    rng = np.random.default_rng(376)
    for t in (.8, 1.7, .45):
        a = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4))
        h = bare + v + v.T + np.kron((a+a.conj().T)/4, np.eye(size))
        psi = expm(-1j*t*h) @ psi
        psi[:2*size] *= .71
    out = psi.reshape(4, -1)
    return out @ out.conj().T


def weights(n, q):
    # Generate the counts by Pascal addition. Sum the actual shell masses,
    # including the extra top shell, and evaluate the KL directly.
    with localcontext() as ctx:
        ctx.prec = n//3 + 60
        edges = [1]
        for _ in range(n):
            edges = [x+y for x, y in zip(edges+[0], [0]+edges)]
        d = []
        for j, b in enumerate(edges+[0]):
            d.append(b*(1+j%2) if 4*j <= n else 4*d[-1])
        assert all(d[j] < d[j+1] for j in range(n+1))
        z = sum(x*q**j for j, x in enumerate(d))
        flags, means = [], []
        for parity in (0, 1):
            used, w, area = 0, D(0), D(0)
            for j in range(n+2):
                take = edges[j] if j <= n and j%2 == parity else 0
                assert take+used <= d[j]
                used = take
                if take:
                    mass = take*q**j/z
                    w += mass
                    area += mass*(D(d[j+1])/d[j]).ln()
            flags.append((1+q)*w)
            means.append(area/w)
        p, r = flags
        kl = p*(p/r).ln() + (1-p)*((1-p)/(1-r)).ln()
        scale = ((1-q)/(1+q))**(2*n)
        assert abs((means[0]-means[1])-2*D(2).ln()) < D('1e-7')
        assert D('0.5') < kl/scale < D('2')
        return float(means[0]-means[1]), float(kl/scale)


if __name__ == '__main__':
    # No wrap at order 26 once N >= 53. The omitted norm is at most eps
    # by the integral Taylor remainder for unitary evolution with ||H|| <= 3.
    eps = Fraction(3**27, factorial(27))
    val, n = min((walk(n), n) for n in range(5, 54))
    assert val - (2+eps)*eps > Fraction(1, 20)
    print('Smallest truncated contrast', float(val), 'at N =', n)
    diff = controlled([1, 0, 2])-controlled([0, 3, 0])
    assert np.max(np.abs(diff)) < 1e-12
    print('Controlled branch, max entry discrepancy', np.max(np.abs(diff)))
    for q in map(D, ['0.0625', '0.091', '0.125']):
        print('q, area/heat separation, scaled KL', q, *weights(512, q))
