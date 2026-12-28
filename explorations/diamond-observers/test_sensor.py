"""P20. Run with Python, NumPy and SciPy. All angles in radians."""
from math import acosh, exp, pi, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import jv
import mpmath as mp

X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1., -1.])
INITIAL = np.array([1., 1.]) / sqrt(2)


def rotate(v, field, time):
    """Rodrigues formula for a Bloch vector in H = field . sigma."""
    norm = np.linalg.norm(field, axis=-1, keepdims=True)
    axis = np.divide(field, norm, out=np.zeros_like(field), where=norm != 0)
    angle = 2 * time * norm
    return (v * np.cos(angle) + np.cross(axis, v) * np.sin(angle)
            + axis * (v * axis).sum(axis=-1, keepdims=True) * (1 - np.cos(angle)))


def circle(d, t, mode, n):
    phi = 2 * pi * np.arange(n) / n
    c = np.cos(d * phi)
    zero = np.zeros_like(phi)
    field = np.stack([zero, zero, c if mode == "direct" else np.cos(phi)], axis=-1)
    v = rotate(np.array([1., 0., 0.]), field, t / 3 if mode == "mixed" else t)
    if mode == "mixed":
        field = np.stack([np.sin(phi), np.cos(phi) / 2, zero], axis=-1)
        v = rotate(v, field, 2 * t / 3)
    p = (1 + v[:, int(mode == "direct")]) / 2
    return np.array([(p * (1 + sign * c)).mean() for sign in (1, -1)])


def hilbert(d, t, mode):
    """Independently exponentiate the spinor and adaptively integrate each law."""
    readout = np.array([1., 1j]) / sqrt(2) if mode == "direct" else INITIAL

    def integrand(phi, sign):
        h = Z * np.cos(d * phi if mode == "direct" else phi)
        if mode == "mixed":
            psi = expm(-1j * h * (t / 3)) @ INITIAL
            h = X * np.sin(phi) + Y * np.cos(phi) / 2
            psi = expm(-1j * h * (2 * t / 3)) @ psi
        else:
            psi = expm(-1j * h * t) @ INITIAL
        return abs(np.vdot(readout, psi)) ** 2 * (1 + sign * np.cos(d * phi)) / (2 * pi)

    return np.array([quad(integrand, 0, 2 * pi, args=(s,), epsabs=2e-13,
                          epsrel=2e-13, limit=500, points=np.linspace(0, 2*pi, 17))[0]
                     for s in (1, -1)])


def tiny_gap(n):
    """High-precision +X amplitude for the mixed run at d = 32."""
    with mp.workdps(55):
        def term(k):
            phi = 2 * mp.pi * k / n
            s, c = mp.sin(phi), mp.cos(phi)
            r = mp.sqrt(s*s + c*c/4)
            a = 8*c/3
            b = 16*r/3
            # <+| exp(-i b n.sigma) exp(-i a Z) |+>
            real = mp.cos(b)*mp.cos(a)
            imag = -mp.sin(b)*(s*mp.cos(a) + c*mp.sin(a)/2)/r
            return 2*mp.cos(32*phi)*(real*real + imag*imag)
        return abs(mp.fsum(map(term, range(n))))/n


def test_sensor():
    errors = np.zeros(3)
    print("mode d T p+ p- gap ceiling")
    for d in (4, 8, 16, 32):
        for mode in ("commuting", "mixed", "direct", "recovery"):
            if mode == "recovery" and d != 8:
                continue
            t = {"recovery": 4., "direct": .5}.get(mode, d / 4)
            p = circle(d, t, mode, 4096)
            gap = abs(p[0] - p[1])
            reference = hilbert(d, t, mode)
            bessel_error = 0.
            if mode != "mixed":
                exact = jv(1, 1) if mode == "direct" else abs(jv(d, 2 * t))
                bessel_error = abs(exact - gap)
            errors = np.maximum(errors, [np.max(abs(p - circle(d, t, mode, 1024))),
                                         np.max(abs(p - reference)), bessel_error])
            bound = exp(-d * (acosh(2) - sqrt(3)/2)) if mode in ("commuting", "mixed") else None
            print(mode, d, t, *(f"{x:.16g}" for x in p), f"{gap:.12g}", bound)
            if bound is not None:
                assert gap <= bound
            if mode == "recovery":
                assert gap >= .2
    print("max |delta| (grid, independent integral, Bessel):", errors)
    assert np.all(errors < 1e-10)
    small = tiny_gap(1024)
    print("mixed d=32 at 55 digits:", mp.nstr(small, 28))
    assert abs(small - tiny_gap(512)) < 1e-45
    assert abs(float(small) - abs(np.diff(circle(32, 8, "mixed", 4096))[0])) < 1e-15


if __name__ == "__main__":
    test_sensor()
