"""Finite algebra checks for D184–186, OpenAI Codex. No fitted data or limit tests."""
from itertools import combinations
import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm

def same(x, y):
    np.testing.assert_allclose(x, y, atol=3e-12, rtol=3e-12)

def exterior(h, k, generator):
    """Use spin configurations for the generator, minors for the group."""
    sets = list(combinations(range(len(h)), k))
    if not generator:
        return np.array([[np.linalg.det(h[np.ix_(a, b)]) for b in sets] for a in sets])
    result = np.zeros((len(sets), len(sets)), complex)
    for i, a in enumerate(sets):
        for j, b in enumerate(sets):
            dx = sorted(set(a) ^ set(b))
            if len(dx) == 2 and dx[1] == dx[0] + 1:
                result[i, j] = h[dx[0], dx[1]]
    return result

def mirror(d):
    """Audit spin convention, reverse order and antisymmetric lift."""
    n = 2*d
    x = np.arange(n) + .5 - d
    off = np.sqrt(1 - (np.arange(1, n) - d)**2 / d**2)
    top = np.diag(off, 1)
    h = top + top.T
    z = np.diag(x)
    y = 1j * (top - top.T)*d/2
    m = np.diag((-1)**np.arange(1, n+1))
    u = .37*d
    r = expm(-1j*u*h)
    same(r.conj().T @ z @ r, np.cos(2*u/d)*z + np.sin(2*u/d)*y)
    half = expm(-1j*np.pi*d/4*h)
    same((half.conj().T @ m @ half)[:d, :d], 0)
    j = np.diag(off * np.linspace(.61, .93, n-1), 1)
    k = j + j.T
    a, b = .17, .29
    first, last = expm(-1j*a*h), expm(-1j*b*k)
    walk = last @ first
    same(m @ walk.conj().T @ m, first @ last)
    many = expm(-1j*b*exterior(k, d, True)) @ expm(-1j*a*exterior(h, d, True))
    same(exterior(walk, d, False), many)
    same(abs(many[0, 0])**2, np.prod(1-np.linalg.svd(walk[d:, :d], compute_uv=False)**2))
    left = np.array([sum(i < d for i in a) for a in combinations(range(n), d)])
    same(left @ abs(many[:, 0])**2, norm(walk[:d, :d])**2)

def folded_grid(d):
    """Test the folded cycle, including the exceptional two-vertex cycle."""
    grid = np.arange(2*d)*np.pi/d
    s = np.roll(np.eye(2*d), 1, axis=0)
    q = np.diag(np.minimum(np.arange(2*d), 2*d-np.arange(2*d)))
    w = q@s-s@q
    same(w.conj().T @ w, np.eye(2*d))
    b = np.array([[.1j, .7], [.3+.2j, -.4]])
    k = np.kron(s, b)
    v = expm(-.81j*(k+k.conj().T))
    effect = v.conj().T @ np.kron(np.eye(2*d), np.diag([1, 0])) @ v
    probs = []
    for angle in grid:
        f = b*np.exp(1j*angle)
        u = expm(-.81j*(f+f.conj().T))
        probs.append(abs(u[0, 0])**2)
    same(effect[0, 2*d].real, np.dot(probs, (-1)**np.arange(2*d))/(2*d))


def clock():
    """Uniform clock integral with a field of discrete energies, in unit cells."""
    B, p = 10, .38
    energy = np.array([0, 1, 2, 5, 7, 9, 12])
    v = np.array([0, 1, 2, 1, 3, 1, 1], float)
    v *= np.sqrt(p*(1-p))/norm(v)
    boost = np.zeros_like(v)
    allowed = energy <= 7
    boost[allowed] = v[allowed]/(1-energy[allowed]/B)
    factor = min(1, norm(v)/norm(boost))
    col = np.zeros_like(v)
    for c in range(B):
        x = factor*boost*(energy <= c)
        x[0] = p
        effect = np.outer(x, x)/p
        assert np.linalg.eigvalsh(effect)[-1] <= 1+1e-13
        col += effect[:, 0]/B
    target = factor*v*allowed
    target[0] = p
    same(col, target)

if __name__ == "__main__":
    for size in range(1, 5):
        mirror(size)
        folded_grid(size)
    clock()
    print("Mirror, leakage, mean transport, folded grid and clock column identities passed.")
