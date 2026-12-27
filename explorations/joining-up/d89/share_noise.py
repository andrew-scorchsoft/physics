"""D89: can random replacement hide inter-rail entanglement?"""
import numpy as np
from share import channel, alternatives, qubit, test


def noisy(m, r, z):
    # z of the residual channel feeds a uniform random rail.
    ks = channel(m, r)
    ks[1:] *= np.sqrt(1-z)
    extra = np.zeros((m*m, m+1, m+1))
    extra[:, 1:, 1:] = (np.sqrt((1-r*r)*z/m) * np.eye(m*m)).reshape(-1, m, m)
    out = np.concatenate((ks, extra))
    assert np.allclose(sum(k.T.conj() @ k for k in out), np.eye(m+1))
    return out


if __name__ == '__main__':
    r = .3
    print("m, random fraction, minimised Choi N, qubit N, alternative N")
    for m in (2, 3, 4, 6, 8, 10, 12, 16):
        full = np.eye(m+1)/np.sqrt(m+1)
        n, z = min((test(noisy(m, r, z), full), z) for z in np.linspace(0, 1, 51))
        ks = noisy(m, r, z)
        print(m, z, *(round(t, 7) for t in (n, test(ks, qubit(m)), test(ks, alternatives(m)))))
