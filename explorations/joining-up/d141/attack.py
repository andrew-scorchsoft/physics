"""D141. Exact Fourier blocks of travelling gratings. See ATTACK.md."""
import os

os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
from scipy.integrate import solve_ivp

# (sqrt(w) q, p/sqrt(w)) to positive- and negative-frequency coordinates
I = np.eye(2)
U = np.block([[I, 1j*I], [I, -1j*I]])/np.sqrt(2.)
row = [0, 0, 1, 1, 2, 2, 3, 3]
col = [2, 3, 2, 3, 0, 1, 0, 1]


def lens(L, d):
    """Every overlapping pair, grouped only by z momentum and transverse norm."""
    x = np.arange(-L, L+1)
    counts = np.bincount((x[:, None]**2 + x**2).ravel())
    r2, k = np.where((counts[:, None] > 0) &
                     (np.arange(len(counts))[:, None] +
                      np.maximum(x*x, (x+d)**2) <= L*L))
    z = x[k]
    return z, r2, counts[r2]


def parameters(L, case):
    """Unscaled kinetic and potential cross-terms, before switching on."""
    d = 2*L-4 if case == "graze" else L
    z, r2, counts = lens(L, d)
    a = np.sqrt(1.+z**2+r2)
    b = np.sqrt(1.+(z+d)**2+r2)
    w = np.hypot(1., d)
    nu = h = 0.
    g = .6
    if case == "static/E":
        g /= L
    if case.startswith(("tuned", "axial")):
        nu = w-1
        g /= np.sqrt(w)
        if case.endswith("/E"):
            g /= L**2
        h = g*d/w
    if case == "fast":
        nu = L**3
    v = g*(z+d)
    if case.startswith("axial"):
        v += h*(r2-z*(z+d))
    if case == "graze":
        h, v = g, g*(1+r2-z*(z+d))
    return a, b, h, v, nu, counts


def blocks(a, b, h, v, nu):
    """Scaled rotating-frame generator, in the U basis."""
    G = np.zeros((len(a), 4, 4), complex)
    G[:, 1, 1] = G[:, 3, 3] = 1j*nu
    G[:, 0, 2], G[:, 1, 3] = a, b
    G[:, 2, 0], G[:, 3, 1] = -a, -b
    G[:, 0, 3] = G[:, 1, 2] = h*np.sqrt(a*b)
    G[:, 2, 1] = G[:, 3, 0] = -v/np.sqrt(a*b)
    return U @ G @ U.conj().T


def spectral(G, a, b):
    """Time average, triangle upper estimate for the supremum and final return."""
    eig, right = np.linalg.eig(G)
    left = np.linalg.inv(right)
    residue = right[:, row, :]*left.transpose(0, 2, 1)[:, col, :]
    # For each beta element integrate the interference of all four exponentials.
    s = eig[:, :, None] + eig[:, None, :].conj()
    integral = np.divide(np.expm1(s), s, out=np.ones_like(s), where=(s != 0))
    avg = ((residue @ integral)*residue.conj()).sum(axis=2).real
    upper = (abs(residue)*np.exp(np.maximum(eig.real, 0))[:, None, :]).sum(axis=2)**2
    weight = np.stack([a, b, a, b], axis=1)[:, row]
    final = (right*np.exp(eig)[:, None, :]) @ left
    return (weight*avg).sum(axis=1), (weight*upper).sum(axis=1), final


def lab(a, b, h, v, nu, smooth=False):
    """Integrate unscaled lab-frame Hamilton equations and energy independently."""
    w = np.stack([a, b], axis=1)[:, :, None]
    q, p = np.split(U.conj().T, 2)
    y0 = np.concatenate([q/np.sqrt(w), p*np.sqrt(w)], axis=1)
    n = y0.size

    def rhs(t, y):
        q, p = np.split(y[:n].reshape(y0.shape), 2, axis=1)
        phase = np.exp(1j*nu*t*np.array([1., -1.]))[:, None]
        if smooth:
            f = np.exp(1-1/(4*t*(1-t))) if 0 < t < 1 else 0.
            phase *= f
        dq = p + h*phase*p[:, ::-1]
        dp = -w*w*q - v[:, None, None]*phase*q[:, ::-1]
        beta1 = (w*q[:, :, 2:] + 1j*p[:, :, 2:])/np.sqrt(2)
        beta2 = (w*q[:, :, :2] - 1j*p[:, :, :2])/np.sqrt(2)
        E = (abs(beta1)**2+abs(beta2)**2).sum(axis=(1, 2))
        return np.concatenate([np.concatenate([dq, dp], axis=1).ravel(), E])

    sol = solve_ivp(rhs, (0., 1.), np.append(y0, np.zeros(len(a))), method="DOP853",
                    rtol=2e-9 if smooth else 1e-11, atol=1e-12 if smooth else 1e-13, t_eval=[1.])
    assert sol.success
    q, p = np.split(sol.y[:n, -1].reshape(y0.shape), 2, axis=1)
    last = U @ np.concatenate([q*np.sqrt(w), p/np.sqrt(w)], axis=1)
    last[:, [1, 3], :] *= np.exp(1j*nu)
    return sol.y[n:, -1].real, last


def metrics(a, counts, avg, final):
    below = a == 1.
    ret = abs(final[below, 0, 0] - np.exp(-1j)).sum()/2
    return counts@avg, avg[below].sum(), ret


if __name__ == "__main__":
    print("case       L       mean E     upper E   k=0 mean E    return")
    for case in ("static", "static/E", "tuned", "tuned/E", "axial", "axial/E", "fast", "graze"):
        for L in (8, 16, 32, 64):
            a, b, h, v, nu, counts = parameters(L, case)
            G = blocks(a, b, h, v, nu)
            avg, upper, final = spectral(G, a, b)
            energy, low, ret = metrics(a, counts, avg, final)
            print(f"{case:8s} {L:3d} {energy:12.5g} {counts@upper:11.5g}"
                  f" {low:12.5g} {ret:11.5g}", flush=True)
            if L == 8:
                avg2, final2 = lab(a, b, h, v, nu)
                diff = max(abs(final2-final).max(), abs(avg2-avg).max())
                print(f"  lab check {diff:.3g}")
                assert diff < 1.e-8
            if case == "graze":
                from scipy.linalg import expm
                i = np.argmin(a+b)
                t = np.pi/(2*h*a[i])
                swap = abs(expm(t*G[i])[1, 0])
                print(f"  high-mode amplitude {swap:.8g} at t={t:.5g}")
                assert abs(swap-1) < 1e-9

    print("Smooth pulse: case      L      mean E   k=0 mean E    return")
    for case in ("static", "tuned", "axial", "graze"):
        for L in (8, 16, 32):
            a, b, h, v, nu, counts = parameters(L, case)
            avg, final = lab(a, b, h, v, nu, smooth=True)
            energy, low, ret = metrics(a, counts, avg, final)
            print(f"{case:8s} {L:3d} {energy:12.5g} {low:12.5g} {ret:11.5g}", flush=True)
