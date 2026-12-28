"""D117. Finite Fourier chains for local controls. See ATTACK.md for units."""
import os

# Small matrices. Avoid threaded BLAS overhead on each ODE step.
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss


def pulse(t):
    x = 2*t - 1
    if abs(x) >= 1:
        return 0., 0.
    f = np.exp(1 - 1/(1-x*x))
    return f, -4*x*f/(1-x*x)**2


def matrices(case, b):
    """Fourier compression. 'cosine' and 'sine' multiply fields by cos z and sin z."""
    shift = np.eye(2*b + 1, k=-1)
    cosine = (shift + shift.T)/2
    sine = (shift - shift.T)/(2j)
    j12 = np.array([[0., -1, 0], [1, 0, 0], [0, 0, 0]])
    j23 = np.roll(j12, (1, 1), axis=(0, 1))
    a = np.kron(cosine, j12)
    v = np.kron(sine, abs(j12))
    c = np.kron(cosine, j23)
    zero = np.zeros_like(a)
    if case == "shear":
        h = np.kron(cosine, abs(j12))/2
        hh = h @ h  # Exact finite-chain compensation, even at the edges.

    def cv(t):
        f, df = pulse(t)
        if case == "rotation":
            return f*a, zero
        if case == "mass":
            return zero, f*v
        if case == "counter":
            return f*a, f*v
        if case == "reversal":
            return f*np.cos(4*np.pi*t)*a, zero
        if case == "helper":
            return f*(a + 2*t*c), zero
        if case == "shear":
            return f*h, df*h + f*f*hh
        raise ValueError(case)

    return cv


def solve(case, r, b=6, n=4, sample=(.5, 1.), axial=False):
    """Evolve incoming negative-frequency basis columns, using q and p directly."""
    mu, weights = leggauss(n) if not axial else (np.ones(1), np.array([2.]))
    j = np.repeat(np.arange(-b, b+1), 3)
    w2 = 1 + r*r + j**2 + 2*r*mu[:, None]*j
    w = np.sqrt(w2)[..., None]
    cv = matrices(case, b)
    incoming = np.eye(len(j), k=-3*b)[:, :3]
    q = incoming/np.sqrt(2*w)
    y = np.array([q, 1j*w*q])

    def rhs(t, state):
        q, p = state.reshape(y.shape)
        c, v = cv(t)
        return np.stack([p + c @ q, -w2[..., None]*q - c.conj().T @ p - v @ q]).ravel()

    out = solve_ivp(rhs, (0., max(sample)), y.ravel(), t_eval=sample,
                    method="DOP853", atol=2e-13, rtol=2e-11)
    assert out.success
    q, p = out.y.T.reshape((len(sample),) + y.shape).swapaxes(0, 1)
    beta = (w*q + 1j*p)/np.sqrt(2*w)
    power = (w*abs(beta)**2).reshape(len(sample), len(mu), -1, 3, 3)
    return r**3 * np.einsum("m,tmjik->tik", weights/2, power)


def split_axial(r, steps, points=25):
    """Independent counterterm check. Alternate exact free, rotation and kick maps."""
    dt = .5/steps
    z = np.arange(points) * (2*np.pi/points)
    w = np.hypot(1, r + np.fft.fftfreq(points, 1/points))[:, None, None]
    q = np.zeros((points, 2, 2), complex)
    q[0] = np.eye(2)/np.sqrt(2*w[0])
    p = 1j*w*q
    c, s = np.cos(w*dt/2), np.sin(w*dt/2)

    def free(q, p):
        return c*q + s/w*p, -s*w*q + c*p

    for i in range(steps):
        q, p = free(q, p)
        q, p = np.fft.ifft([q, p], axis=1)
        strength = dt*pulse((i + .5)*dt)[0]
        angle = strength*np.cos(z)[:, None]/2
        u, v = np.cos(angle), np.sin(angle)

        def rotate(x):
            return np.stack([u*x[:, 0] - v*x[:, 1], v*x[:, 0] + u*x[:, 1]], axis=1)

        q, p = rotate(q), rotate(p)
        p -= strength*np.sin(z)[:, None, None]*q[:, ::-1]
        q, p = np.fft.fft([rotate(q), rotate(p)], axis=1)
        q, p = free(q, p)
    return r**3/2*np.sum(abs(w*q + 1j*p)**2, axis=0)


def shear_check(r):
    """Independent check from the two adjacent Fourier amplitudes of the shear."""
    w0 = np.hypot(r, 1)
    return r**3/(16*w0)


if __name__ == "__main__":
    print("case, radius, mid-pulse, after switch-off")
    for case in ("rotation", "mass", "counter", "reversal", "helper", "shear"):
        for r in (8, 16, 32, 64, 128):
            mid, end = solve(case, r).sum(axis=(1, 2))
            print(f"{case:9s} {r:3d} {mid:12.7g} {end:12.5g}", flush=True)
            if case == "shear":
                assert abs(mid/shear_check(r)-1) < 1e-8 and end < 1e-10
            if r == 64:
                check = solve(case, r, b=9, n=8, sample=(.5,)).sum()
                print(f"  wider chain and angular grid, relative change {check/mid-1:+.3g}")
                assert abs(check/mid-1) < 1e-5
    print("axial counterterm, radius, 1 to 2, 2 to 1, total")
    for r in (8, 16, 32, 64, 128):
        mid, = solve("counter", r, sample=(.5,), axial=True)
        print(f"{r:3d} {mid[1,0]:12.5g} {mid[0,1]:12.5g} {mid.sum():12.5g}")
    reference = solve("counter", 64, sample=(.5,), axial=True)[0, :2, :2]
    extrapolated = (4*split_axial(64, 2048) - split_axial(64, 1024))/3
    discrepancy = np.max(np.abs(extrapolated/reference - 1))
    print(f"independent split map, max relative discrepancy {discrepancy:.3g}")
    assert discrepancy < 1e-6
