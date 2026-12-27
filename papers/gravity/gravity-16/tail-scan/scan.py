"""Exploratory finite-element test of a truncated G15 power segment.

See README.md here for the scaling, trial space and limitations. The three
element variables are y, z, g. K is the rescaled wave number, k the exponent.
"""
import numpy as np
from scipy.linalg import cholesky_banded


def outer(a, b=None):
    """One outer product per element, allowing a shared second vector."""
    return a[:, :, None] * (a if b is None else b)[:, None, :]


def fem(k, K, n=256, eps=1e-7):
    """Assemble the scaled lower band with the left trace eliminated."""
    d = 3 - k
    j = 2/d - 1/(d + 0.5)
    nodes = np.geomspace(eps, 1, n + 1)
    dx = np.diff(nodes)
    band = np.zeros((6, 3*n + 3))
    eye = np.eye(3)
    yp, zp, gp = [a / dx[:, None] for a in np.hstack([-eye, eye])]

    for w0 in [0.5 - 0.5/np.sqrt(3), 0.5 + 0.5/np.sqrt(3)]:
        x = (nodes[:-1] + dx*w0)[:, None]
        C = 2 - x**0.5
        q = j*x**k
        v = q - x**3*(2/d - x**0.5/(d + 0.5))
        S = 4*k/x**2
        u = 0.5/x**0.5
        t2 = u*q
        m = K**2/q
        D = K**2 + x*q*C
        H = D/q
        E = S*m*(1 - x**3*S*C/(2*H) - v*S/H
                 + S*v*(x**2*m*S + 2*x**2*u + 2*m)/(8*H**2))

        y, z, g = np.hstack([(1 - w0)*eye, w0*eye])
        w = (K**2*g - x*t2*z)/D
        local = v[..., None] * (
            S[..., None]*outer(yp + w/2)
            + (t2/K**2)[..., None]*outer(zp + w - x*K**2*S/(2*D)*y)
            + outer(gp + t2/D*z + q*C/D*g + K**2*S/(2*D)*y)
        )
        local += (outer(((1 + 2*k)*u + E)*y, y[None, :])
                  + outer(u*z, z[None, :]) + outer(H*w, w))
        cross = outer((k - 0.5)*u*z + (0.5*x*x*S*C - x*S*S*m*v/(8*H))*w,
                      y[None, :])
        local = (local + cross + cross.transpose(0, 2, 1))*dx[:, None, None]/2
        for row in range(6):
            for col in range(row + 1):
                band[row - col, col:3*n + col:3] += local[:, row, col]

    band = band[:, 3:]
    scale = np.sqrt(abs(band[0]))
    band /= scale
    for offset in range(6):
        band[offset, :len(scale) - offset] /= scale[offset:]
    return band


if __name__ == "__main__":
    for k in [0.24, 0.1, 0.03, 0.01, 0.001, 1e-5, 1e-8]:
        failed = []
        for K in np.geomspace(1e-5, 1e5, 101):
            matrix = fem(k, K)
            try:
                cholesky_banded(matrix, lower=True)
            except np.linalg.LinAlgError:
                failed.append(float(K))
        print("k=", k, "failed Cholesky at", failed, flush=True)
