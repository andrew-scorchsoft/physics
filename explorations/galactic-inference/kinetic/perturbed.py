"""D170. Projected radial energy for the two finite optical corrections."""
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import make_interp_spline
from scipy.sparse.linalg import LinearOperator, eigsh

from forward import K, SHAPES, positivity, rule, spline_inverse, star, target
from spectrum import FOUR_PI, moments


def susceptibility(x, N, r, sol):
    """Correction divided by amplitude, directly and by parts, at fixed radius."""
    nodes, wt = rule(10)
    out = np.zeros((2, len(r)))
    slope = sol.derivative()
    for i in np.flatnonzero(x < sol.t[-1]):
        # Break the u integral at the spline's distinct knots.
        edges = np.sqrt(np.r_[0., np.unique(sol.t[sol.t > x[i]]) - x[i]]) / N[i]
        du = np.diff(edges)[:, None]
        u2 = (edges[:-1, None] + du * nodes)**2
        weights = FOUR_PI * wt * du
        H = np.sqrt(1 + K * u2)
        z = x[i] + N[i]**2 * u2
        ell = (2 / 3) * r[i]**2 * u2
        dg, dh = slope(z).transpose(2, 0, 1)
        out[0, i] = -2 * N[i] * np.sum(weights * u2 * H**3 * (dg + ell * dh))
        g, h = sol(z).transpose(2, 0, 1)
        out[1, i] = np.sum(weights * (H**3 * (g + 3 * ell * h)
                                      + 3 * K * u2 * H * (g + ell * h))) / N[i]
    return out


def norm2(B, w, dr, n):
    """Midpoint quadrature of the mass-projected kernel in SPECTRUM.md."""
    stride = (len(B) - 1) // (2 * n)
    assert stride * 2 * n == len(B) - 1
    h = stride * dr
    cumulative = cumulative_simpson(B[::stride], dx=h, initial=0.)
    total = cumulative[-1]
    S = cumulative[1::2]
    a = np.sqrt(2 * h * w[::stride][1::2])

    def apply(v):
        b = a * v
        right = np.cumsum(b[::-1])[::-1] - b
        return a * (np.cumsum(S * b) + S * (right - (S @ b) / total))

    op = LinearOperator((n, n), matvec=apply, dtype=float)
    return eigsh(op, k=1, which="LA", v0=np.ones(n), tol=1e-13,
                 return_eigenvectors=False)[0]


def check(seed, shape, intervals):
    eps = shape[2]
    sol = spline_inverse(seed, intervals, shape)
    signs = positivity(seed, sol, shape)
    assert min(signs) > 0.2
    profile, _, E0, rs, _ = seed
    n = intervals * 2
    r = np.linspace(0., rs, 2 * n + 1)
    # B(0)=0. No w(0) is used. Avoid calling target at its removable singularity.
    u = r[1:]
    Y, U = profile(u)
    x, F, fields, q, j, N = target(u, seed, 384, shape)
    seed_moments = moments(128)
    chi0, parts0 = np.array([seed_moments(y)[2:] for y in Y]).T / E0
    direct, parts = susceptibility(x, N, u, sol)
    print("inverse", intervals, "sign ratios", signs, "peak |delta chi|",
          eps * max(abs(direct)), "parts mismatch", eps * max(abs(direct - parts)))
    assert max(abs(direct - parts)) < 1e-8 * max(abs(direct))

    # Independent check from the specified stresses without the velocity inverse.
    # F[1] includes the N^6/c_1 factor, so no division by tiny r^2 is needed.
    anis = F[1] * (4 * np.pi / 15) / N**6
    data = np.stack([fields[0], anis, u**2], axis=1)
    den_x, anis_x, a_x = make_interp_spline(x, data, k=7)(x, nu=1).T
    stress = -2 * N * (den_x + a_x * (K * anis + 2 * N**2 * anis_x))
    mismatch = max(abs(stress - direct)) / max(abs(direct))
    print("stress discrepancy relative to correction peak", mismatch)
    assert mismatch < 5e-4

    def estimate(m, chi, amplitude):
        s = np.sqrt(1 - 2 * (K * U / u + amplitude * K**2 * u**2 * j))
        B = np.r_[0., FOUR_PI * u**2 * s * chi]
        w = np.r_[0., N * (1 + 2 * q) / (s**3 * u**2)]
        return norm2(B, w, r[1], m)

    values = []
    for m in (n // 4, n // 2, n):
        base = estimate(m, chi0, 0.)
        corrected = estimate(m, chi0 + eps * direct, eps)
        alt = estimate(m, parts0 + eps * parts, eps)
        print(f"  n={m:4} norm²={corrected:.12f} gap={1-corrected:.12f}"
              f" gap change={base-corrected:+.6e} parts gap={1-alt:.12f}")
        assert abs(corrected - alt) < 1e-9
        values.append(corrected)
    delta = np.diff(values)
    assert abs(delta[0] / delta[1] - 4) < .05
    gap = 1 - values[-1] - delta[-1] / 3
    stress_norm = estimate(n, chi0 + eps * stress, eps)
    print(f"  extrapolated gap={gap:.12f} stress norm error={stress_norm-corrected:+.3e}")
    assert abs(stress_norm - corrected) < 1e-10
    assert gap > 1 / 32
    return gap


if __name__ == "__main__":
    seed = star(256)
    for shape in SHAPES:
        print("Profile", shape)
        coarse, fine = (check(seed, shape, k) for k in (512, 1024))
        assert abs(coarse - fine) < 1e-8
