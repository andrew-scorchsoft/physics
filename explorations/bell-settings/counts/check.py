"""D119. Finite CHSH values, independent of the asymptotic estimates."""
from math import comb, pi
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import ndtr
from scipy.stats import binom


def fourier(n, L, noise):
    """Traces via products of single-qubit rotations. One row per noise level."""
    assert n % 2 == 0 and L % 4 == 2 and max(noise) < L/5
    m = np.arange(L)
    a = pi / L
    f = np.sign(np.cos(2*a*m))
    g = []
    for s in noise:
        if s == 0:
            g.append(f)
            continue
        # Sum Gaussian mass in positive bins centred at integer multiples of L.
        x = np.arange(-2, 4)[:, None]*L - m
        g.append(2*(ndtr((x + L/4)/s) - ndtr((x - L/4)/s)).sum(axis=0) - 1)
    k = m[1::2]  # half-period antisymmetry
    c = np.fft.fft(f).real[k]/L
    d = np.fft.fft(g).real[:, k]/L
    b = a*k
    plus = np.cos(b[:, None] + b)
    minus = np.cos(b[:, None] - b)
    r = d @ (plus**n @ c)
    u = []
    for z in b:
        h = (np.cos(z)*np.cos(b)[:, None, None]*plus
             - np.sin(z)*np.sin(b)[:, None, None]*minus)
        u.append(c @ ((h**n @ c) @ c))
    return r, d @ u


def flips(n, L, noise):
    """Transition probabilities of B in the X basis, grouped by Hamming distance."""
    k = np.arange(1, L//2 + 1, 2)
    a = pi*k/L
    c = 2*(-1.)**(k//2)/(L*np.sin(a))
    h = np.arange(0, n+1, 2)
    amplitude = np.zeros_like(h, dtype=float)
    for w, angle in zip(c[:-1], a[:-1]):  # combine +k and -k
        amplitude += 2*w*np.sqrt(binom.pmf(h, n, np.sin(angle)**2))
    amplitude[-1] += c[-1]  # Nyquist frequency occurs just once
    weights = amplitude**2
    assert abs(weights.sum()-1) < 1e-10
    # Conditional on h, the unchanged and flipped bits give independent sums.
    # Only k' = +/- k survive to working precision at these sizes.
    assert np.cos(2*pi/L)**n < 1e-18
    v = np.abs(np.cos(2*a))
    moments = np.array([np.sum((weights + weights[::-1])*x**h) for x in v])
    moments[-1] = 1
    t = 2*pi/L
    # Smooth the continuous square wave, then fold harmonics onto the grid.
    j = np.arange(1, 501, 2)
    assert min(noise)*t*500 > 20
    d = 2*(-1.)**(j//2)/(pi*j)*np.exp(-0.5*(noise[:, None]*t*j)**2)
    freq = np.minimum(j % L, L - j % L)//2
    return 2*d @ c[freq], 2*d @ (c*moments)[freq]


def spin(n, t, s):
    """Direct CHSH evaluation in every spin sector, at any frequency t."""
    def bob(C):
        return 0.75*C - C @ C @ C/16

    def smooth(m):
        if s == 0:
            return np.sign(np.cos(t*m))
        j = np.arange(1, 501, 2)
        assert s*t*500 > 20
        return (4*(-1.)**(j//2)/(pi*j)*np.exp(-0.5*(s*t*j)**2)
                @ np.cos(np.outer(j*t, m)))

    total = 0.
    for j in range(n//2+1):
        m = np.arange(-j, j+1)
        off = 0.5*np.sqrt((j-m[:-1])*(j+m[:-1]+1))
        _, V = eigh_tridiagonal(np.zeros(len(m)), off)
        f = np.sign(np.cos(t*m))
        A, B = (V*f) @ V.T, np.diag(f)
        p, q = bob(A+B), bob(A-B)
        g = smooth(m)
        value = np.sum(((V*g) @ V.T)*(p+q)) + g @ np.diag(p-q)
        copies = comb(n, n//2-j)*(2*j+1)//(n//2+j+1)
        total += value*(copies/2**n)
    return total


def limit(c):
    """Positive odd harmonics with both signs combined, at t*s = 2*c."""
    j = np.arange(1, 501, 2, dtype=float)
    p = 8/(pi*j)**2
    q = p*np.exp(-2*(c*j)**2)
    return (9*q.sum() - q @ np.exp(-2*np.outer(j,j)**2) @ p)/4


if __name__ == "__main__":
    print("       n    L    s/n^.25       s          r           u           S     limit")
    for L in [6, 10, 14, 18, 30, 54, 98]:
        n = 2*round((L/pi)**4/2)
        ratios = np.array([.05])
        if L == 98:
            ratios = np.array([.025, .05, .075, .10, .125])
        noise = ratios*n**.25
        r, u = fourier(n, L, noise)
        S = (9*r-u)/4
        if L <= 14:
            assert abs(S[0] - spin(n, 2*pi/L, noise[0])) < 1e-10
        else:
            rr, uu = flips(n, L, noise)
            assert np.max(np.abs(rr-r) + np.abs(uu-u)) < 1e-9
        for row in zip(ratios, noise, r, u, S):
            print(f"{n:8} {L:4} {row[0]:10.3f} {row[1]:10.6f}",
                  *(f"{v:11.8f}" for v in row[2:]), f"{limit(row[0]):11.8f}")
