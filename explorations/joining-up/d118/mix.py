"""One-dimensional tangent experiment. Try to beat the position readout."""
import numpy as np
from scipy.linalg import eigvalsh


def trial(alpha, dx, gaussian=False, seed=118):
    rng = np.random.default_rng(seed)
    x = np.arange(-8, 8 + dx/2, dx)
    y = np.arange(-16, 16 + dx/2, dx)
    psi = np.exp(-alpha * (x[:, None]-y)**2)
    if gaussian:
        psi *= np.exp(-x[:, None]**2/16)
    psi /= np.linalg.norm(psi)
    gram = np.exp(-0.5*(1-alpha)*(x[:, None]-x)**2)

    def score(v):
        w = abs(v)
        return eigvalsh(gram*w[:, None]*w, subset_by_index=[len(x)-1]*2)[0]

    top = np.array([score(v) for v in psi.T])
    start = sum(top)
    best = 0
    for _ in range(500):
        i, j = rng.choice(len(y), size=2, replace=False)
        u, v = psi[:, i], psi[:, j]
        t = rng.uniform(0, np.pi/2)
        c, s = np.cos(t), np.sin(t)
        phase = np.exp(1j*rng.uniform(0, 2*np.pi))
        gain = score(c*u + phase*s*v) + score(s*u - phase*c*v) - top[i] - top[j]
        best = max(best, gain)
    return start, best


if __name__ == '__main__':
    for alpha in (.125, .25, .5, .875):
        for dx in (1, .5, .25):
            print(alpha, dx, *trial(alpha, dx), *trial(alpha, dx, True))
