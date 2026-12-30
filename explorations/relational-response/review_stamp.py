"""Independent numerical attacks on the D270 instrument bounds. Run as a script.

A column maps (b, i) to (k, j, g) with output battery index i + b - k.
Index i is relative to the lowest occupied interval endpoint N - 1.
We include two private degenerate states g. All energy blocks are separate.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss


def random_map(n, length, rng):
    v = np.zeros((n, length, n, n, 2), complex)
    for q in range(length + n - 1):
        columns = [(b, q-b) for b in range(n) if 0 <= q-b < length]
        z = rng.standard_normal((n*n*2, len(columns), 2)) @ np.array([1., 1j])
        for col, (b, i) in zip(np.linalg.qr(z)[0].T, columns):
            v[b, i] = col.reshape(n, n, 2)
    return v


def align(v, r, omit_output=False):
    n = v.shape[0]
    x = np.linalg.norm(v, axis=(-2, -1))
    result = np.zeros_like(v)
    b, i, k, j = np.ogrid[:n, :len(r), :n, :n]
    phase = (b - (0 if omit_output else k))*j*(2*np.pi/n) - np.angle(r[i])
    result[..., 0] = x[..., None] * np.exp(1j * phase) / np.sqrt(n)
    return result


def upper(v, r):
    n = v.shape[0]
    w = np.linalg.norm(v, axis=(-2, -1)) * np.abs(r)[None, :, None]
    date = cosine = survival = 0.
    for b, i in np.ndindex(n, len(r)):
        for c in range(n):
            a = i+b-c
            if 0 <= a < len(r):
                dot = w[b, i] @ w[c, a]
                date += dot * np.sinc((b-c)/n)
                if c == b+1:
                    cosine += dot
            for k in range(n):
                l = k+c-b
                if 0 <= l < n:
                    survival += w[b, i, k]*w[c, i, l]
    return np.array([date/n**2, cosine/n, survival/n**2])


def propagate(v, r):
    n = v.shape[0]
    levels = np.arange(n)
    centre = 2*np.pi*levels/n
    t, weights = leggauss(20)
    weights /= 2
    phi = (centre[:, None] + t*np.pi/n).ravel()
    psi = np.exp(-1j * phi[:, None] * levels)/np.sqrt(n)

    # Contract the actual map into output battery bins, with no dephasing
    # except what is implicit in reading the pointer and the public hand.
    size = len(r) + 2*(n-1)
    out = np.zeros((len(phi), n, n, 2, size), complex)
    for b, i, k in np.ndindex(n, len(r), n):
        out[:, k, :, :, n-1+i+b-k] += psi[:, b, None, None]*r[i]*v[b, i, k]
    pointer = (np.abs(out)**2).sum(axis=(1, 3, 4))
    assert np.max(np.abs(pointer.sum(axis=1)-1)) < 2.e-13
    cosine = (pointer*np.cos(phi[:, None] - centre)).sum(axis=1)
    date = pointer[np.arange(len(phi)), np.repeat(levels, len(t))]

    # Free evolution to the next boundary followed by the public projective read.
    end = np.repeat(centre + np.pi/n, len(t))
    future = np.exp(-1j*(end-phi)[:, None]*levels)
    expected = np.exp(-1j*end[:, None]*levels)/np.sqrt(n)
    passed = np.einsum('tk,tkjga->tjga', expected.conj()*future, out)
    survival = (np.abs(passed)**2).sum(axis=(1, 2, 3))
    bins = np.stack([date, cosine, survival]).reshape(3, n, -1) @ weights
    # Reading just the last boundary gives the same offset distribution as
    # the next read. Intermediate readings project onto its backwards images.
    at_end = np.exp(-1j * (2*np.pi - np.pi/n - phi)[:, None]*levels)
    basis = np.exp(-1j * (centre[:, None] - np.pi/n)*levels)/np.sqrt(n)
    final = np.einsum('lk,tk,tkjga->tljga', basis.conj(), at_end, out)
    offsets = (np.abs(final)**2).sum(axis=(2, 3, 4)).reshape(n, len(t), n)
    bins_final = np.einsum('jtl,t->jl', offsets, weights)
    np.testing.assert_allclose(bins_final[:, 0], bins[2], rtol=0, atol=2.e-13)
    return bins.mean(axis=1), np.ptp(bins_final, axis=0).max()


def check():
    rng = np.random.default_rng(270)
    residual = 0.
    count = 0
    for n in range(2, 7):
        for length in (1, 2, 5, 8):
            for _ in range(3):
                # A mix of single levels, unequal amplitudes, phases and holes.
                r = rng.standard_normal((length, 2)) @ np.array([1., 1j])
                if length >= 5:
                    r[2] = 0.
                r /= np.linalg.norm(r)
                v = random_map(n, length, rng)
                bounds = upper(v, r)
                scores, _ = propagate(v, r)
                assert np.all(scores <= bounds + 2.e-13)
                scores, spread = propagate(align(v, r), r)
                residual = max(residual, np.max(np.abs(scores-bounds)), spread)
                count += 1
    print(f'{count} cases. Largest aligned error or bin spread {residual:.3g}')
    assert residual < 2.e-13
    # At x constant and N=2, removing the output phase costs 1/4 survival.
    v = np.ones((2, 2, 2, 2, 2))/np.sqrt(8) + 0j
    r = np.ones(2)/np.sqrt(2)
    aligned = propagate(align(v, r), r)[0]
    omitted = propagate(align(v, r, omit_output=True), r)[0]
    print('Aligned and omitted (date, cosine, survival)', aligned, omitted)
    np.testing.assert_allclose(aligned - omitted, [0, 0, .25], atol=2.e-13)


if __name__ == '__main__':
    check()
