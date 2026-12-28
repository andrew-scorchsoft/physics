"""P23 frozen at 422b090b. Run with Python, NumPy and mpmath. No input data."""
import mpmath as mp
import numpy as np


CASES = [(64, 4), (125, 5), (216, 6)]


def direct(d, n, points):
    """Evolve each imprint block, transform the labels, then count both bits."""
    q = 2*d + 1
    j = np.arange(-n, n+1)
    h = np.arange(q) * (2*np.pi/q)
    phi = (np.arange(points)+0.37) * (2*np.pi/points)
    s = np.pi*n/2
    short = d - 6*np.pi - 2*s
    assert min(np.pi, s, short/2) >= 1
    # The two equal branches have the same state up to the long drive.
    # Work on one, then split its amplitude equally before applying +/-Z.
    registers = np.ones((points, len(j)), complex) / np.sqrt(len(j))
    for col, label in enumerate(j):
        m = abs(label)
        if not m:
            continue
        # Symmetric m-spin basis, ordered by the number of excited spins.
        k = np.arange(m)
        hop = np.sqrt((m-k)*(k+1))*np.pi/(2*s)
        rot = np.exp(1j*np.sign(label)*phi)
        H = np.zeros((points, m+1, m+1), complex)
        H[:, k+1, k] = rot[:, None]*hop
        H[:, k, k+1] = H[:, k+1, k].conj()
        energies, vectors = np.linalg.eigh(H)
        assert np.max(abs(energies)) < 1+1e-13  # dH/dphi is a shifted H
        initial = vectors[:, 0, :].conj()
        final = np.sum(vectors[:, m, :]*np.exp(-1j*s*energies)*initial, axis=1)
        assert np.max(abs(abs(final)**2 - 1)) < 1e-13
        registers[:, col] *= (1j)**int(m) * final

    # Fourier isometry on the fully rotated subspaces. The omitted spin
    # outputs have zero probability in exact arithmetic.
    amp = (registers @ np.exp(-1j*np.outer(j, h))) / np.sqrt(2*q)
    field = np.sin(phi[:, None]-h)
    known_phase = np.exp(1j*d*h)
    modulation = np.cos(d*phi)
    laws = np.stack([1+modulation, 1-modulation])
    assert np.max(abs(laws.mean(axis=1)-1)) < 1e-13
    results = []
    for z in (short, d, 0):  # off means idle during the allotted time
        drive = np.exp(0.5j*z*field)
        left = amp * drive * known_phase
        right = amp * drive.conj()
        yes = (abs(left+right)**2).sum(axis=1)/2
        no = (abs(left-right)**2).sum(axis=1)/2
        assert np.max(abs(yes+no-1)) < 1e-13
        results.append(laws @ yes / points)
    return results


def quadrature(d, n, order):
    """Integrate conditional probabilities in the shifted angle x=phi-h."""
    q, m = 2*d+1, 2*n+1
    # Angle addition represents both cosines by dot products with
    # (1, cos(dh), -sin(dh)). Average their outer products over actual labels.
    # No assumption that any of the moments vanish.
    gram = mp.zeros(3)
    for l in range(q):
        angle = 2*mp.pi*d*l/q
        row = mp.matrix([1, mp.cos(angle), -mp.sin(angle)])
        gram += row*row.T/q

    nodes, weights = mp.gauss_quadrature(order, "legendre")
    results = [[mp.mpf(0), mp.mpf(0)] for _ in range(3)]
    zs = (d-(6+n)*mp.pi, d, 0)
    for panel in range(q):
        for node, weight in zip(nodes, weights):
            x = mp.pi*((2*panel+1+node)/q - 1)
            # Geometric sum of the rotated spin phases. Even quadrature
            # orders avoid the removable singularity at zero.
            factor = (mp.sin(m*x/2)/mp.sin(x/2))**2/(2*m)
            factor *= weight/(2*q)
            c, s, sx = mp.cos(d*x), mp.sin(d*x), mp.sin(x)
            for result, z in zip(results, zs):
                u, v = mp.cos(z*sx), mp.sin(z*sx)
                avg = [gram[k, 0]+u*gram[k, 1]+v*gram[k, 2] for k in range(3)]
                diff = c*avg[1]+s*avg[2]
                result[0] += factor*(avg[0]+diff)
                result[1] += factor*(avg[0]-diff)
    return results


def prediction(d, n, z):
    # Only the comparator uses Bessel functions.
    orders = range(-n, n+1)
    return abs(mp.fsum(mp.besselj(d-j+k, z) for j in orders for k in orders))/(2*(2*n+1))


def gap(pair):
    return abs(pair[0]-pair[1])


def main():
    mp.mp.dps = 50
    print("NumPy", np.__version__, "mpmath", mp.__version__)
    print("d mode reference direct quadrature |gap errors|A,B max|p changes|A,B max|p diff|")
    for d, n in CASES:
        a1, a2 = (direct(d, n, size) for size in (1024, 2048))
        b1, b2 = (quadrature(d, n, order) for order in (16, 24))
        expected = [prediction(d, n, d-(6+n)*mp.pi), prediction(d, n, d), mp.mpf(0)]
        for i, name in enumerate(("deadline", "extended", "off")):
            err_a = abs(mp.mpf(gap(a2[i]))-expected[i])
            err_b = abs(gap(b2[i])-expected[i])
            refine_a = max(abs(a2[i]-a1[i]))
            refine_b = max(abs(x-y) for x, y in zip(b2[i], b1[i]))
            cross = max(abs(mp.mpf(x)-y) for x, y in zip(a2[i], b2[i]))
            print(d, name, *(mp.nstr(x, 13) for x in (expected[i], mp.mpf(gap(a2[i])), gap(b2[i]))),
                  *(mp.nstr(mp.mpf(x), 5) for x in (err_a, err_b, refine_a, refine_b, cross)))
            assert max(err_a, err_b, refine_a, refine_b, cross) <= 1e-10


if __name__ == "__main__":
    main()
