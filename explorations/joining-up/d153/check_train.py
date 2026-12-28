"""D153. Direct finite matrix tests for COST.md, run with Python 3."""
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm, norm, solve_sylvester


def train(level):
    # Use integer phase labels modulo 3, in chronological order.
    phases = [0]
    for _ in range(level):
        phases = phases + [(j + 1) % 3 for j in phases] + phases
    return phases


def check_grid():
    embedding = np.vstack([np.eye(2), -1j * np.eye(2)]) / np.sqrt(2)
    err = 0.
    for z in np.linspace(.75, 1.25, 65):
        rotations = []
        for phase in range(3):
            u = np.exp(2j * np.pi * phase / 3)
            j = np.array([[0, u], [u.conjugate(), 0]])
            r = np.block([[j.real, -j.imag], [j.imag, j.real]])
            assert np.array_equal(r, r.T)
            rotations.append((expm(-.5j*np.pi*z*r), expm(-.5j*np.pi*z*j)))
        for level in range(5):
            labels = train(level)
            v = embedding.copy()
            b = np.eye(2)
            for label in labels:
                r, j = rotations[label]
                v = r @ v
                b = j @ b
                err = max(err, norm(v - embedding @ b))
            a = np.cos(.5*np.pi*z)**len(labels)
            # Include both source rows, and test the full complex amplitude.
            err = max(err, norm(v[::2, 0] - a*embedding[::2, 0]),
                      norm(np.diag(b) - a), abs(norm(v[1::2, 0])**2 + a*a - 1))
    print(f"Maximum absolute discrepancy on grid {err:.3g}")
    assert err < 2e-13


def check_edge():
    # Build four-field matrices explicitly at z=5/4, where a is negative.
    with mp.workdps(85):
        rotations = []
        for j in range(3):
            c, s = mp.cospi(2*mp.mpf(j)/3), mp.sinpi(2*mp.mpf(j)/3)
            r = mp.matrix([[0,c,0,-s], [c,0,s,0], [0,s,0,c], [-s,0,c,0]])
            rotations.append(mp.expm(-5j*mp.pi*r/8))
        initial = mp.matrix([1,0,-1j,0])/mp.sqrt(2)
        for level in range(5):
            labels = train(level)
            v = initial.copy()
            for label in labels:
                v = rotations[label]*v
            a = mp.cospi(mp.mpf(5)/8)**len(labels)
            source = mp.matrix([v[0],0,v[2],0])
            rel = mp.norm(source - a*initial)/abs(a)
            print(len(labels), mp.nstr(mp.norm(source), 10), mp.nstr(rel, 3))
            assert rel < mp.mpf("1e-47")


def check_sign():
    # A(t) is block diagonal, B(t) off diagonal. Solve X A - A X = B.
    def ab(t):
        p = -1j*np.array([[2+t, .2*t], [.2*t, 3-t*t]])
        q = -1j*np.array([[.1*t, .3+t*t], [.3+t*t, -.2*t]])
        zero = np.zeros_like(p)
        return (np.block([[p, zero], [zero, -p]]),
                np.block([[zero, q], [-q, zero]]))

    def invert(t, rhs):
        a, _ = ab(t)
        x = np.zeros_like(a)
        x[:2, 2:] = solve_sylvester(-a[:2, :2], a[2:, 2:], rhs[:2, 2:])
        x[2:, :2] = solve_sylvester(-a[2:, 2:], a[:2, :2], rhs[2:, :2])
        return x

    def x(t):
        return invert(t, ab(t)[1])

    def diff(f, t, h=0.0002):
        return (f(t-2*h) - 8*f(t-h) + 8*f(t+h) - f(t+2*h))/(12*h)

    def y(t):
        return invert(t, diff(x, t))

    def ode(t, s):
        return (sum(ab(t)) @ s.reshape(4, 4)).ravel()

    t0 = .37
    identity = np.eye(4, dtype=complex)
    def flow(t):
        return solve_ivp(ode, (t0, t), identity.ravel(), method='DOP853',
                         rtol=1e-12, atol=1e-14).y[:, -1].reshape(4, 4)

    a, b = ab(t0)
    for sign in [1, -1]:
        def m(t):
            return identity - x(t) + sign*y(t)
        residual = (diff(lambda t: m(t) @ flow(t), t0) - a @ m(t0)
                    - sign*diff(y, t0) - (m(t0)-identity) @ b)
        expected = (sign-1)*diff(x, t0)
        print(f"Sign {sign:+d}, residual norm {norm(residual):.5g}")
        assert norm(residual - expected) < 1e-8
        if sign < 0:
            assert norm(residual) > .1


if __name__ == "__main__":
    check_grid()
    check_edge()
    check_sign()
