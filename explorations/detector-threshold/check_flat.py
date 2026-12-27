"""Deterministic overlap and orientation checks for FLAT.md (NumPy, SciPy).

Only the geometric integrals are tested. No detector simulation or finite
density calibration enters the checks.
"""
from math import asin, cos, gamma, pi, sin, sqrt

import numpy as np
from scipy.special import kve, roots_hermite, roots_legendre

from check_rounded import RATE, check_gaussian, close, geometry


D, H = geometry(4)
a = RATE * H
Z = pi/(2*a*H)
v0 = D/(2*RATE)
v1, v2 = v0+1/(2*a*H**2), v0+1/(2*a)


def raw(r, theta, quadratic=False):
    """Direct integral of G_D in six independent coordinates, Eq. (3)."""
    # Evaluate the two longitudinal variables independently of the other four.
    nodes, weights = roots_hermite(16)
    u, wu = nodes/sqrt(2*a), weights/sqrt(2*a)
    longitudinal = np.sum(np.outer(wu, wu)*np.exp(
        -RATE/D*((u[:, None]+u[None, :])/H)**2))/H**2
    if quadratic:
        z, wz = u, wu
    else:
        z, wz = roots_legendre(80)  # [-1,1], exp(-8a) below 10^-8
        z = 1.25*z
        wz = 1.25*wz*np.exp(-8*a*z**4)
    yy = np.repeat(u, len(z))
    zz = r*np.tile(z, len(u))
    w = np.outer(wu, wz).ravel()
    yrot = cos(theta)*yy - sin(theta)*zz
    zrot = sin(theta)*yy + cos(theta)*zz
    total = 0.
    for j in range(0, len(w), 128):
        sl = slice(j, j+128)
        s = ((yy[sl, None]+yrot[None, :])**2
             + (zz[sl, None]+zrot[None, :])**2)
        total += np.sum(np.outer(w[sl], w)*np.exp((-RATE/D)*s))
    return RATE*(RATE/(pi*D))**1.5*longitudinal*total


def scaled(r, theta, n=192):
    """Eq. (10), i.e. raw overlap multiplied by r/(lambda Z^2)."""
    tau = r*sin(theta)
    c, s = cos(theta), sin(theta)
    var = v0*np.eye(2) + np.array([[1+c*c, c*s], [c*s, s*s]])/(4*a)
    inv = np.linalg.inv(var)
    x, w = roots_legendre(n)
    width = min(1.25, 10*sqrt(v2)/max(1, tau))
    t = width*x[None, :]
    scale = 10*sqrt(v2)
    y = scale*x[:, None]
    q = inv[0, 0]*(tau*t)**2 - 2*inv[0, 1]*tau*t*y + inv[1, 1]*y*y
    ker = np.exp(-q/2 - 8*a*((y/r-t*c)**4 + t**4))
    norm = (2*pi)**1.5*sqrt(v1*np.linalg.det(var))
    return width*scale*np.sum(np.outer(w, w)*ker)/norm


def angular(tau):
    """Independent Bessel K evaluation of B(tau)."""
    b = tau*tau/(2*v2)
    if not b:
        integral = gamma(.25)/(2*(16*a)**.25)
    else:
        integral = .5*sqrt(b/(16*a))*kve(.25, b*b/(128*a))
    return integral/(2*pi*sqrt(v1*v2))


def main():
    old = check_gaussian(D, H)*(pi/(2*a))**3/H**2
    for theta in (0., .37, pi/2):
        close(raw(1, theta, True), old, 1e-11)
        for r in (4., 8.):
            direct = raw(r, theta)
            other = scaled(r, theta, 384)*RATE*Z**2/r
            print(f"r={r:g}, angle={theta:.6g}, raw/reduced={direct/other:.12g}")
            close(direct, other, 5e-9)

    for r in (16, 128, 1024):
        # Normalise at the predicted power in each regime.
        aligned = scaled(r, 0.)/angular(0.)
        shrinking = scaled(r, asin(2/r))/angular(2.)
        crossed = r*scaled(r, pi/2)*sqrt(2*pi*v1)
        print(f"r={r}, aligned={aligned:.9f}, shrinking={shrinking:.9f}, "
              f"crossed={crossed:.9f}")
    close(aligned, 1., 1e-5)
    close(shrinking, 1., 1e-5)
    close(crossed, 1., 1e-8)


if __name__ == "__main__":
    main()
