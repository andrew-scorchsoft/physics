"""Checks of TURN103, TWO103 and the power sums in ALLVIEWS103.
Tests the coefficient algebra only. Run with Python and NumPy.
"""
from fractions import Fraction as F
import numpy as np


def aperture(n):
    x, w = np.polynomial.legendre.leggauss(n)
    r = x*x
    a = (1-r)/4
    w *= np.exp(-4*np.log(a)**2)
    w /= w.sum()
    W = 1 + 4*r*np.log(a)/a
    p = np.column_stack([r**i for i in range(4)])
    cols = np.column_stack([W, p[:, :3]])
    raw = p.T @ (w[:, None]*cols)
    assert np.allclose(raw[:, 0], -2*np.arange(4)*raw[:, 1], atol=1e-13)
    gains, _ = np.linalg.qr(np.sqrt(w[:, None])*p)
    b = np.sqrt(w[:, None])*cols
    orth = gains.T @ b
    rel = np.linalg.norm(b[:, 0]-gains[:, :3]@orth[:3, 0])/np.linalg.norm(b[:, 0])
    return np.array([np.linalg.det(raw), np.linalg.cond(raw), np.linalg.cond(orth),
                     np.linalg.cond(orth/np.linalg.norm(b, axis=0)), rel])


def check_exact():
    u, d = F(9, 25), F(22, 100)
    bound = (-16*(3-u)*u*u*(F(111, 100)**2+F(1, 2)**2)
             + 64*u*(1-u)*(1-3*u/2)*d*d/2 + 8*(3-u)*u)
    assert bound == F(-3380058, 9765625)
    print("Uniform bound (turned Figure 6):", bound)
    for j in range(3):
        assert sum(k**j for k in (1, 5, 6)) == sum(k**j for k in (2, 3, 7))
    offsets = np.sqrt([1, 2, 3, 5, 6, 7])/2
    assert np.min(np.diff(offsets)) > .06 and offsets[-1]+.03 < 1.5


def primitive(f, spacing):
    return np.r_[0., np.cumsum((f[:-1]+f[1:])*(spacing/2))]


def avg(f):
    return (f[1:-1].sum()+(f[0]+f[-1])/2)/(len(f)-1)


def turned(n, R, distance):
    L = R+1
    s = np.linspace(-L/2, L/2, n+1)
    ds = L/n
    v, D = (R-1)/L, 2*np.sqrt(R)
    u, w = v*v, 1-v*v
    psi, H, Hp = np.zeros((3, n+1))
    for centre in [-distance, distance]:
        x = (s-centre)/.22
        keep = np.abs(x) < 1
        x = x[keep]
        den = 1-x*x
        phi = np.exp(1-1/den)
        log1 = -2*x/(den**2*.22)
        log2 = -2*(1+3*x*x)/(den**3*.22**2)
        psi[keep] = phi
        H[keep] = phi*log1
        Hp[keep] = phi*(log1**2+log2)
    chi = primitive(psi, ds)
    M = chi[-1]/2
    chi -= M
    K = avg(s*s*psi**2+2*(chi**2-M*M))
    constant = (64*u*w*w*M*M - 16*(3-u)*u*u*avg(s**4*H**2)
                + 32*u*w*(2-3*u)*K)
    linear = 32*((3-u)*u*avg(s*s*H**2)+(2-u)*w*avg(psi**2))
    quadratic = -16*(3-u)*avg(H**2)
    out = []
    for z in (0., .123, .5):
        q = z*z
        g = 4*H*(q-u*s*s)
        axial = L/D*(4*v*Hp*(q-u*s*s)-8*v*s*H)
        ax = primitive(axial, 1/n)
        free = primitive(8*z*H, 1/n)
        general = -3*avg(g*g)+D**2*(avg((ax-avg(ax))**2)+avg(free**2))
        out.append(general-(constant+linear*q+quadratic*q*q))
    return np.abs(out).max()


if __name__ == "__main__":
    check_exact()
    vals = aperture(160)
    assert np.allclose(vals, aperture(96), atol=1e-18, rtol=1e-8)
    print("det, three condition numbers, relative residual:", vals)
    for size in (20000, 200000):
        err = max(turned(size, R, d) for R in (4., 6., 5+2*np.sqrt(6)) for d in (.50, 1.11))
        print("Maximum bracket discrepancy for", size, "panels:", err)
    assert err < 1e-5
